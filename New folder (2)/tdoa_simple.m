clc
clear
close all

%% PARAMETERS

Fs = 6.144e6;
c  = 3e8;

%% SENSOR POSITIONS (meters)

x1 = 0;      y1 = 0;
x2 = 47904;  y2 = 0;
x3 = 0;      y3 = 44528;

%% TRUE POSITION (for validation)

x_true = 26613;
y_true = 22264;

%% LOAD IQ DATA

data1 = load('station1.txt');
data2 = load('station2.txt');
data3 = load('station3.txt');

I1 = data1(:,1); Q1 = data1(:,2);
I2 = data2(:,1); Q2 = data2(:,2);
I3 = data3(:,1); Q3 = data3(:,2);

%% FORM COMPLEX SIGNALS

s1 = I1 + 1j*Q1;
s2 = I2 + 1j*Q2;
s3 = I3 + 1j*Q3;

%% REMOVE DC

s1 = s1 - mean(s1);
s2 = s2 - mean(s2);
s3 = s3 - mean(s3);

%% SAME LENGTH

N = min([length(s1) length(s2) length(s3)]);

s1 = s1(1:N);
s2 = s2(1:N);
s3 = s3(1:N);

%% =========================================================
%  ENERGY DETECTION (CFAR) — Stage 1
%  Divide stream into 256-sample blocks, compute mean power
%  per block, apply adaptive threshold (10 dB above local
%  noise estimate).  Cluster detected blocks into windows.
%% =========================================================

BLOCK     = 256;       % samples per energy block (~41 us)
N_TRAIN   = 16;        % CFAR training cells each side
N_GUARD   = 4;         % CFAR guard cells each side
THRESH_DB = 10;        % dB above noise floor
BURST_SAMP = round(120e-6 * Fs);   % ~737 samples (full ADS-B burst)
GAP_BLOCKS = 6;        % max gap (blocks) to merge into one window

% --- compute block energies for all 3 stations ---
nb1 = floor(N/BLOCK);
nb2 = nb1;
nb3 = nb1;

E1b = mean(abs(reshape(s1(1:nb1*BLOCK), BLOCK, nb1)).^2, 1);
E2b = mean(abs(reshape(s2(1:nb2*BLOCK), BLOCK, nb2)).^2, 1);
E3b = mean(abs(reshape(s3(1:nb3*BLOCK), BLOCK, nb3)).^2, 1);

fprintf('Total energy Station1 = %.2e\n', sum(abs(s1).^2))
fprintf('Total energy Station2 = %.2e\n', sum(abs(s2).^2))
fprintf('Total energy Station3 = %.2e\n\n', sum(abs(s3).^2))

% --- CFAR detection on each station's block energies ---
% Returns candidate windows [start_sample, end_sample]

HALF = N_TRAIN + N_GUARD;
THR  = 10^(THRESH_DB/10);

cands1 = []; cands2 = []; cands3 = [];

for si = 1:3

    if si == 1,  Eb = E1b;  nb = nb1;
    elseif si==2, Eb = E2b; nb = nb2;
    else          Eb = E3b; nb = nb3;
    end

    det_idx = [];
    for i = HALF+1 : nb-HALF
        left  = Eb(i-HALF       : i-N_GUARD-1);
        right = Eb(i+N_GUARD+1  : i+HALF);
        noise_est = mean([left, right]);
        if Eb(i) > THR * noise_est
            det_idx(end+1) = i; %#ok<AGROW>
        end
    end

    % cluster adjacent detected blocks into burst windows
    cands = zeros(0,2);
    if ~isempty(det_idx)
        seg_s = det_idx(1);  seg_e = det_idx(1);
        for i = 2:length(det_idx)
            if det_idx(i) - det_idx(i-1) > GAP_BLOCKS
                cands(end+1,:) = [(seg_s-1)*BLOCK+1, min(N, seg_e*BLOCK+BURST_SAMP)]; %#ok<AGROW>
                seg_s = det_idx(i);
            end
            seg_e = det_idx(i);
        end
        cands(end+1,:) = [(seg_s-1)*BLOCK+1, min(N, seg_e*BLOCK+BURST_SAMP)];
    end

    if     si==1, cands1 = cands;
    elseif si==2, cands2 = cands;
    else          cands3 = cands;
    end

end

fprintf('CFAR candidates — BS1:%d  BS2:%d  BS3:%d\n', ...
        size(cands1,1), size(cands2,1), size(cands3,1));

%% =========================================================
%  PREAMBLE MATCHED FILTER — Stage 2
%  Build ADS-B 4-pulse template (49 samples at 6.144 MHz).
%  Slide over envelope of each candidate window.
%  Normalized score (0-1) is amplitude-independent.
%  Returns k_peak = exact sample where preamble starts.
%% =========================================================

MF_THRESH    = 0.55;   % normalized match threshold
MIN_GAP      = BURST_SAMP;

% Build preamble template (binary, 49 samples)
T_LEN    = round(8e-6 * Fs);   % 49 samples
tmpl     = zeros(1, T_LEN);
pulses   = [0.0 0.5; 1.0 1.5; 3.5 4.0; 4.5 5.0] * 1e-6;
for p = 1:size(pulses,1)
    i0 = max(1,    round(pulses(p,1)*Fs)+1);
    i1 = min(T_LEN, round(pulses(p,2)*Fs));
    tmpl(i0:i1) = 1;
end
tmpl_norm = norm(tmpl);

% Run preamble detection on each station
det1 = []; det2 = []; det3 = [];

for si = 1:3

    if     si==1, sig = s1; cands = cands1;
    elseif si==2, sig = s2; cands = cands2;
    else          sig = s3; cands = cands3;
    end

    dets      = zeros(0,2);   % [k_peak, mf_score]
    last_peak = 1 - MIN_GAP;

    for ci = 1:size(cands,1)
        cs = cands(ci,1);
        ce = min(cands(ci,2), N);
        if (ce-cs+1) < T_LEN, continue; end

        win     = abs(sig(cs:ce));       % envelope
        n_valid = length(win) - T_LEN + 1;
        if n_valid < 1, continue; end

        % sliding dot product (matched filter)
        mf_raw = zeros(n_valid,1);
        for k = 1:n_valid
            mf_raw(k) = sum(win(k:k+T_LEN-1) .* tmpl(:));
        end

        % local energy for normalization
        win2    = win.^2;
        loc_e   = zeros(n_valid,1);
        for k = 1:n_valid
            loc_e(k) = sum(win2(k:k+T_LEN-1));
        end
        mf_norm = mf_raw ./ (sqrt(loc_e) * tmpl_norm + 1e-10);

        % pick best peak above threshold
        [scores_s, order] = sort(mf_norm, 'descend');
        for pi = 1:length(order)
            if scores_s(pi) < MF_THRESH, break; end
            k_glob = cs + order(pi) - 1;
            if k_glob - last_peak < MIN_GAP, continue; end
            dets(end+1,:) = [k_glob, scores_s(pi)]; %#ok<AGROW>
            last_peak = k_glob;
        end
    end

    if ~isempty(dets)
        dets = sortrows(dets,1);
    end

    if     si==1, det1 = dets;
    elseif si==2, det2 = dets;
    else          det3 = dets;
    end

end

fprintf('Preamble confirmed — BS1:%d  BS2:%d  BS3:%d\n', ...
        size(det1,1), size(det2,1), size(det3,1));

if isempty(det1) || isempty(det2) || isempty(det3)
    error('No preamble detected at one or more stations. Lower MF_THRESH or check data.');
end

%% =========================================================
%  BURST ASSOCIATION + WINDOW EXTRACTION — Stage 3
%  Match the same burst across 3 stations by sample proximity.
%  Use the first matched event for GCC-PHAT.
%  Extract a padded window around k_peak for correlation.
%% =========================================================

CORR_PAD    = 1024;                         % samples either side of burst
MAX_LAG     = 1024;                         % GCC-PHAT search range (samples)
MAX_DELTA   = MAX_LAG;                      % association tolerance (samples)

k1 = 0; k2 = 0; k3 = 0;
found = false;

for i = 1:size(det1,1)
    for j = 1:size(det2,1)
        for k = 1:size(det3,1)
            if abs(det2(j,1)-det1(i,1)) <= MAX_DELTA && ...
               abs(det3(k,1)-det1(i,1)) <= MAX_DELTA
                k1 = det1(i,1);
                k2 = det2(j,1);
                k3 = det3(k,1);
                found = true;
                break;
            end
        end
        if found, break; end
    end
    if found, break; end
end

if ~found
    error('Could not associate burst across all 3 stations.');
end

fprintf('\nMatched burst — k1=%d  k2=%d  k3=%d\n', k1, k2, k3);
fprintf('Coarse TDOA12 = %+.2f us\n',   (k2-k1)/Fs*1e6);
fprintf('Coarse TDOA13 = %+.2f us\n\n', (k3-k1)/Fs*1e6);

% extract padded windows
w1 = s1( max(1,k1-CORR_PAD) : min(N,k1+BURST_SAMP+CORR_PAD) );
w2 = s2( max(1,k2-CORR_PAD) : min(N,k2+BURST_SAMP+CORR_PAD) );
w3 = s3( max(1,k3-CORR_PAD) : min(N,k3+BURST_SAMP+CORR_PAD) );

%% =========================================================
%  GCC-PHAT CROSS CORRELATION — Stage 4
%  Operates on the extracted burst windows (not full signal).
%  PHAT whitening sharpens the peak.
%  Parabolic interpolation gives sub-sample lag.
%% =========================================================

Lw = max([length(w1) length(w2) length(w3)]);
L  = 2^nextpow2(2*Lw);

W1 = fft(w1, L);
W2 = fft(w2, L);
W3 = fft(w3, L);

G12 = W1 .* conj(W2);
G13 = W1 .* conj(W3);
G23 = W2 .* conj(W3);

G12 = G12 ./ (abs(G12) + eps);
G13 = G13 ./ (abs(G13) + eps);
G23 = G23 ./ (abs(G23) + eps);

R12 = real(ifft(G12));
R13 = real(ifft(G13));
R23 = real(ifft(G23));

R12 = fftshift(R12);
R13 = fftshift(R13);
R23 = fftshift(R23);

lags = (-L/2 : L/2-1);

% restrict search to +/- MAX_LAG
centre  = L/2 + 1;
lo      = centre - MAX_LAG;
hi      = centre + MAX_LAG;

[~,idx12] = max(abs(R12(lo:hi)));  idx12 = idx12 + lo - 1;
[~,idx13] = max(abs(R13(lo:hi)));  idx13 = idx13 + lo - 1;
[~,idx23] = max(abs(R23(lo:hi)));  idx23 = idx23 + lo - 1;

% sub-sample parabolic interpolation
lag12 = lags(idx12);
lag13 = lags(idx13);
lag23 = lags(idx23);

if idx12>1 && idx12<L
    ya=abs(R12(idx12-1)); yb=abs(R12(idx12)); yc=abs(R12(idx12+1));
    if abs(2*(ya-2*yb+yc)) > 1e-10
        lag12 = lag12 + (ya-yc)/(2*(ya-2*yb+yc));
    end
end
if idx13>1 && idx13<L
    ya=abs(R13(idx13-1)); yb=abs(R13(idx13)); yc=abs(R13(idx13+1));
    if abs(2*(ya-2*yb+yc)) > 1e-10
        lag13 = lag13 + (ya-yc)/(2*(ya-2*yb+yc));
    end
end
if idx23>1 && idx23<L
    ya=abs(R23(idx23-1)); yb=abs(R23(idx23)); yc=abs(R23(idx23+1));
    if abs(2*(ya-2*yb+yc)) > 1e-10
        lag23 = lag23 + (ya-yc)/(2*(ya-2*yb+yc));
    end
end

%% TDOA + RANGE DIFFERENCE

tdoa12 = lag12 / Fs;
tdoa13 = lag13 / Fs;
tdoa23 = lag23 / Fs;

d12 = c * tdoa12;
d13 = c * tdoa13;
d23 = c * tdoa23;

fprintf('GCC-PHAT results:\n')
fprintf('  lag12 = %+.3f samp  TDOA = %+.3f us  dR = %+.1f m\n', lag12, tdoa12*1e6, d12)
fprintf('  lag13 = %+.3f samp  TDOA = %+.3f us  dR = %+.1f m\n', lag13, tdoa13*1e6, d13)
fprintf('  lag23 = %+.3f samp  TDOA = %+.3f us  dR = %+.1f m\n\n', lag23, tdoa23*1e6, d23)

%% =========================================================
%  GRID BASED TDOA LOCALIZATION — Stage 5 (your original)
%% =========================================================

xmin = -10000;
xmax =  80000;
ymin = -10000;
ymax =  80000;
grid_step = 200;

best_error = inf;
x_est = 0;
y_est = 0;

for x = xmin:grid_step:xmax
    for y = ymin:grid_step:ymax

        r1 = sqrt((x-x1)^2 + (y-y1)^2);
        r2 = sqrt((x-x2)^2 + (y-y2)^2);
        r3 = sqrt((x-x3)^2 + (y-y3)^2);

        d12_pred = r2 - r1;
        d13_pred = r3 - r1;
        d23_pred = r3 - r2;

        err = abs(d12_pred-d12) + ...
              abs(d13_pred-d13) + ...
              abs(d23_pred-d23);

        if err < best_error
            best_error = err;
            x_est = x;
            y_est = y;
        end

    end
end

%% =========================================================
%  CONVERT TO LAT/LON
%% =========================================================

lat1 = 17.0;
lon1 = 78.0;

meters_per_deg_lat = 111320;
meters_per_deg_lon = 111320 * cosd(lat1);

lat_est  = lat1 + y_est  / meters_per_deg_lat;
lon_est  = lon1 + x_est  / meters_per_deg_lon;

lat_true = 17.2;
lon_true = 78.25;

%% ERROR

error_m = sqrt((x_est-x_true)^2 + (y_est-y_true)^2);

%% =========================================================
%  RESULTS
%% =========================================================

fprintf('=========== GRID TDOA RESULT ===========\n')
fprintf('Estimated X = %.2f m\n', x_est)
fprintf('Estimated Y = %.2f m\n\n', y_est)
fprintf('Estimated lat = %.6f\n', lat_est)
fprintf('Estimated lon = %.6f\n\n', lon_est)
fprintf('Position Error = %.2f meters\n', error_m)

%% =========================================================
%  PLOT
%% =========================================================

figure
hold on

plot([x1 x2 x3], [y1 y2 y3], 'b^', 'MarkerSize', 12, 'MarkerFaceColor', 'b')
plot(x_est,  y_est,  'r*', 'MarkerSize', 15, 'LineWidth', 2)
plot(x_true, y_true, 'g*', 'MarkerSize', 15, 'LineWidth', 2)

legend('Base Stations', 'Estimated', 'True')
xlabel('X meters')
ylabel('Y meters')
title(sprintf('Grid TDOA Localization | Error = %.1f m', error_m))
grid on
axis equal
hold off

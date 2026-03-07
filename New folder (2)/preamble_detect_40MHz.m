clc
clear
close all

%% =========================================================
%  ADS-B PREAMBLE DETECTION — 40 MHz dataset
%  Finds all preamble start samples in the IQ recording.
%  Expects to see ~26 peaks (26 ADS-B frames in dataset).
%% =========================================================

%% ----------------------------------------------------------
%  PARAMETERS  — adjust to match your dataset
%% ----------------------------------------------------------

Fs          = 40e6;        % sample rate Hz
MF_THRESH   = 0.4;        % normalized preamble score threshold (0–1)
                           % lower if missing peaks, raise if too many false alarms
MIN_GAP_US  = 50;         % minimum gap between two detections (us)
                           % ADS-B burst = 120us, so 50us safe minimum

%% ----------------------------------------------------------
%  LOAD DATA
%  Handles 3 common formats automatically — pick your case
%% ----------------------------------------------------------

filename = 'adsb_data.txt';   % ← change to your filename

raw = load(filename);

% Detect format from shape
[nrows, ncols] = size(raw);
fprintf('Raw data shape: %d rows x %d cols\n', nrows, ncols);

if ncols == 2
    % Two columns: I and Q separated
    I = double(raw(:,1));
    Q = double(raw(:,2));
    fprintf('Format: two-column I/Q\n');

elseif ncols == 1
    % Single column: interleaved I,Q,I,Q,...
    I = double(raw(1:2:end));
    Q = double(raw(2:2:end));
    fprintf('Format: interleaved single column\n');

else
    error('Unexpected column count %d. Edit load section manually.', ncols);
end

%% ----------------------------------------------------------
%  FORM COMPLEX SIGNAL + DC REMOVAL
%% ----------------------------------------------------------

s = I + 1j*Q;
s = s - mean(s);           % remove DC offset
N = length(s);

fprintf('Total IQ samples: %d  (%.2f ms at %.0f MHz)\n', ...
        N, N/Fs*1000, Fs/1e6);

%% ----------------------------------------------------------
%  COMPUTE ENVELOPE
%  envelope = |s| = sqrt(I^2 + Q^2)
%  This converts 16-bit complex signal to real power signal.
%  Preamble template will be correlated against this.
%% ----------------------------------------------------------

env = abs(s);

%% ----------------------------------------------------------
%  BUILD ADS-B PREAMBLE TEMPLATE  @ 40 MHz
%
%  ADS-B preamble = 8 us total, 4 pulses:
%    Pulse 1 : 0.0 – 0.5 us
%    Gap     : 0.5 – 1.0 us
%    Pulse 2 : 1.0 – 1.5 us
%    Gap     : 1.5 – 3.5 us  (2 us silence)
%    Pulse 3 : 3.5 – 4.0 us
%    Gap     : 4.0 – 4.5 us
%    Pulse 4 : 4.5 – 5.0 us
%    Silence : 5.0 – 8.0 us
%
%  At 40 MHz: 1 us = 40 samples
%  Total template length = 8 us × 40 = 320 samples
%% ----------------------------------------------------------

T_LEN   = round(8e-6 * Fs);      % 320 samples
tmpl    = zeros(1, T_LEN);

pulses_us = [0.0  0.5;            % pulse 1
             1.0  1.5;            % pulse 2
             3.5  4.0;            % pulse 3
             4.5  5.0];           % pulse 4

for p = 1:size(pulses_us,1)
    i0 = round(pulses_us(p,1) * 1e-6 * Fs) + 1;   % 1-based
    i1 = round(pulses_us(p,2) * 1e-6 * Fs);
    i0 = max(1, i0);
    i1 = min(T_LEN, i1);
    tmpl(i0:i1) = 1.0;
end

tmpl_norm = norm(tmpl);

fprintf('\nTemplate length: %d samples (%.1f us)\n', T_LEN, T_LEN/Fs*1e6);
fprintf('Pulse samples per half-us: %.1f\n', 0.5e-6*Fs);

% Visualize template
figure('Name','Preamble Template','Position',[100 100 800 250]);
t_axis = (0:T_LEN-1) / Fs * 1e6;
stem(t_axis, tmpl, 'filled', 'MarkerSize', 3);
xlabel('Time (us)'); ylabel('Template value');
title(sprintf('ADS-B Preamble Template @ %.0f MHz  (%d samples)', Fs/1e6, T_LEN));
grid on;
xlim([0 8]);

%% ----------------------------------------------------------
%  NORMALIZED MATCHED FILTER
%
%  For each position k, compute:
%    raw_score[k]  = dot(envelope[k:k+T_LEN-1], template)
%    local_e[k]    = sum(envelope[k:k+T_LEN-1].^2)
%    norm_score[k] = raw_score[k] / (sqrt(local_e[k]) * tmpl_norm)
%
%  Using xcorr for efficiency (equivalent to sliding dot product).
%  Local energy computed via convolution with ones vector.
%% ----------------------------------------------------------

fprintf('\nRunning matched filter on %d samples...\n', N);

% Raw cross correlation (valid region only)
% xcorr(a,b): for b=template, valid start index = T_LEN in output
xc       = xcorr(env, tmpl);                    % length = N + T_LEN - 1
n_valid  = N - T_LEN + 1;
mf_raw   = real(xc(T_LEN : T_LEN + n_valid - 1));   % (n_valid x 1)

% Local energy via convolution
env2     = env .^ 2;
local_e  = conv(env2, ones(1, T_LEN), 'valid');  % (n_valid x 1)
local_e  = max(local_e, 1e-10);                  % avoid div by zero

% Normalized score
mf_norm  = mf_raw(:) ./ (sqrt(local_e(:)) .* tmpl_norm + 1e-10);

fprintf('Matched filter done. Score range: [%.3f, %.3f]\n', ...
        min(mf_norm), max(mf_norm));

%% ----------------------------------------------------------
%  PEAK DETECTION
%  Find all peaks above threshold, enforcing minimum gap
%  between consecutive detections.
%% ----------------------------------------------------------

MIN_GAP_SAMP = round(MIN_GAP_US * 1e-6 * Fs);

% Find all positions above threshold
above_thresh = find(mf_norm > MF_THRESH);

% Cluster and pick best peak in each cluster
peak_samples = [];
peak_scores  = [];

if ~isempty(above_thresh)
    seg_start = above_thresh(1);
    seg_end   = above_thresh(1);

    for i = 2:length(above_thresh)
        if above_thresh(i) - above_thresh(i-1) > MIN_GAP_SAMP
            % Process current segment: find best score
            [best_sc, best_idx] = max(mf_norm(seg_start:seg_end));
            peak_samples(end+1) = seg_start + best_idx - 1; %#ok<AGROW>
            peak_scores(end+1)  = best_sc;                  %#ok<AGROW>
            seg_start = above_thresh(i);
        end
        seg_end = above_thresh(i);
    end
    % Last segment
    [best_sc, best_idx] = max(mf_norm(seg_start:seg_end));
    peak_samples(end+1) = seg_start + best_idx - 1;
    peak_scores(end+1)  = best_sc;
end

n_peaks = length(peak_samples);
fprintf('\n=== PREAMBLE DETECTION RESULTS ===\n');
fprintf('Threshold        : %.2f\n', MF_THRESH);
fprintf('Peaks found      : %d  (expected ~26)\n', n_peaks);
fprintf('Min gap enforced : %d samples (%.1f us)\n\n', ...
        MIN_GAP_SAMP, MIN_GAP_US);

%% ----------------------------------------------------------
%  PRINT EACH DETECTION
%% ----------------------------------------------------------

fprintf('  #   Sample     Time (us)    Score\n');
fprintf('  ──  ─────────  ───────────  ─────\n');
for i = 1:n_peaks
    t_us = peak_samples(i) / Fs * 1e6;
    fprintf('  %2d  %8d   %10.2f   %.3f\n', ...
            i, peak_samples(i), t_us, peak_scores(i));
end

if n_peaks ~= 26
    fprintf('\n⚠ Expected 26, got %d.\n', n_peaks);
    if n_peaks < 26
        fprintf('  → Lower MF_THRESH (currently %.2f) or check data format.\n', MF_THRESH);
    else
        fprintf('  → Raise MF_THRESH (currently %.2f) to reduce false alarms.\n', MF_THRESH);
    end
end

%% ----------------------------------------------------------
%  INTER-BURST SPACING
%  Check spacing between consecutive detections.
%  Real ADS-B bursts should be spaced by multiples of
%  the transmission interval (~0.5s for aircraft, or
%  fixed if it is a recorded test dataset).
%% ----------------------------------------------------------

if n_peaks > 1
    gaps_samp = diff(peak_samples);
    gaps_us   = gaps_samp / Fs * 1e6;
    fprintf('\nInter-burst gaps:\n');
    for i = 1:length(gaps_us)
        fprintf('  Burst %2d → %2d :  %d samples  (%.2f us)\n', ...
                i, i+1, gaps_samp(i), gaps_us(i));
    end
end

%% ----------------------------------------------------------
%  PLOTS
%% ----------------------------------------------------------

% --- Plot 1: Full envelope + detected peaks ---
figure('Name','Preamble Detection Overview','Position',[100 400 1200 400]);
t_ms = (0:N-1) / Fs * 1000;
plot(t_ms, env, 'Color',[0.4 0.6 1.0], 'LineWidth', 0.5);
hold on;

for i = 1:n_peaks
    xline(peak_samples(i)/Fs*1000, 'r--', 'LineWidth', 1.2);
end

% Mark peaks on envelope
for i = 1:n_peaks
    k = peak_samples(i);
    plot(k/Fs*1000, env(k), 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
end

xlabel('Time (ms)'); ylabel('Envelope |IQ|');
title(sprintf('ADS-B Envelope — %d preambles detected (threshold=%.2f)', ...
      n_peaks, MF_THRESH));
grid on; legend('Envelope', 'Detected preambles');

% --- Plot 2: Normalized MF score ---
figure('Name','Matched Filter Output','Position',[100 850 1200 350]);
k_axis = (0:n_valid-1);
plot(k_axis/Fs*1000, mf_norm, 'b', 'LineWidth', 0.5);
hold on;
yline(MF_THRESH, 'r--', sprintf('Threshold = %.2f', MF_THRESH), ...
      'LabelVerticalAlignment','bottom', 'LineWidth', 1.5);

for i = 1:n_peaks
    plot(peak_samples(i)/Fs*1000, peak_scores(i), ...
         'rv', 'MarkerSize', 10, 'MarkerFaceColor','r');
end

xlabel('Time (ms)'); ylabel('Normalized score');
title(sprintf('Preamble Matched Filter Output — %d peaks above threshold', n_peaks));
grid on; ylim([0 1.1]);

% --- Plot 3: Zoom into first detected burst ---
if n_peaks > 0
    k0     = max(1,   peak_samples(1) - round(2e-6*Fs));
    k1     = min(N,   peak_samples(1) + round(150e-6*Fs));
    t_zoom = (k0:k1) / Fs * 1e6;

    figure('Name','First Detected Burst Zoom','Position',[100 1200 1000 350]);
    plot(t_zoom, env(k0:k1), 'b', 'LineWidth', 1.2);
    hold on;
    xline(peak_samples(1)/Fs*1e6, 'r--', 'Preamble start', 'LineWidth', 1.5);
    xline((peak_samples(1)+T_LEN)/Fs*1e6, 'g--', 'Data start', 'LineWidth', 1.5);
    xlabel('Time (us)'); ylabel('Envelope |IQ|');
    title(sprintf('Burst 1 zoom — preamble at sample %d', peak_samples(1)));
    grid on;
end

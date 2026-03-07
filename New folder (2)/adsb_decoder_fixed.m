%% =========================================================
%  ADS-B DECODER — MATLAB 2015 COMPATIBLE (FIXED)
%
%  Fixes applied:
%    1. CFAR removed — replaced with simple absolute threshold
%       (diagnostic showed CFAR was rejecting everything)
%    2. CRC table as plain decimal numbers (no 0x prefix)
%    3. CRC computed without table — direct polynomial method
%       (avoids all type conversion issues)
%    4. No functions, no end keywords, flat script
%
%  Set filename below and press Run (F5)
%% =========================================================

clc; clear; close all;

%% --- CHANGE THIS TO YOUR FILE ---
filename = 'adsb_data.txt';
%% --------------------------------

%% ----------------------------------------------------------
%  PARAMETERS
%% ----------------------------------------------------------
Fs             = 6.144e6;
FRAME_LEN      = 2050;
HEADER_LEN     = 2;
PAYLOAD_LEN    = 2048;
PREAMBLE_SAMP  = 49;
BIT_SAMP       = 6;
HALF_BIT       = 3;
MSG_BITS       = 112;
MSG_SAMP       = MSG_BITS * BIT_SAMP;   % 672

MF_THRESH      = 0.40;     % lower = more sensitive
MIN_GAP_SAMP   = 737;      % ~120 us minimum gap between bursts

% Simple energy threshold — fraction of peak envelope
% Set to 0 to scan everything (slowest but most complete)
ENERGY_THRESH_FRAC = 0.05;  % windows where mean envelope > 5% of max

fprintf('\n=======================================================\n');
fprintf('  ADS-B DECODER  |  Fs=6.144MHz  |  %s\n', filename);
fprintf('=======================================================\n\n');

%% ----------------------------------------------------------
%  STAGE 1: PARSE FILE
%% ----------------------------------------------------------
fprintf('Stage 1: Parsing file...\n');

fid = fopen(filename, 'r');
if fid == -1
    error('Cannot open file: %s', filename);
end
raw_lines = textscan(fid, '%s', 'Delimiter', '\n', 'WhiteSpace', '');
fclose(fid);
raw_lines   = raw_lines{1};
total_lines = length(raw_lines);
fprintf('  Total lines : %d\n', total_lines);

% Convert hex to uint32
raw_vals = zeros(total_lines, 1, 'uint32');
for k = 1:total_lines
    ln = strtrim(raw_lines{k});
    if ~isempty(ln)
        raw_vals(k) = uint32(hex2dec(ln));
    end
end
clear raw_lines;

% Extract IQ samples — skip 2 header lines per frame
n_full    = floor(total_lines / FRAME_LEN);
leftover  = total_lines - n_full * FRAME_LEN;
n_partial = max(0, leftover - HEADER_LEN);
n_total   = n_full * PAYLOAD_LEN + n_partial;

I_flat   = zeros(n_total, 1, 'single');
Q_flat   = zeros(n_total, 1, 'single');
iq_idx   = 1;
line_idx = 1;

for f = 1:n_full
    line_idx = line_idx + HEADER_LEN;
    for k = 1:PAYLOAD_LEN
        word  = raw_vals(line_idx);
        q_raw = double(bitshift(word, -16));
        i_raw = double(bitand(word, uint32(65535)));
        if q_raw >= 32768, q_raw = q_raw - 65536; end
        if i_raw >= 32768, i_raw = i_raw - 65536; end
        I_flat(iq_idx) = single(i_raw);
        Q_flat(iq_idx) = single(q_raw);
        iq_idx   = iq_idx + 1;
        line_idx = line_idx + 1;
    end
end

if n_partial > 0
    line_idx = line_idx + HEADER_LEN;
    for k = 1:n_partial
        if line_idx > total_lines, break; end
        word  = raw_vals(line_idx);
        q_raw = double(bitshift(word, -16));
        i_raw = double(bitand(word, uint32(65535)));
        if q_raw >= 32768, q_raw = q_raw - 65536; end
        if i_raw >= 32768, i_raw = i_raw - 65536; end
        I_flat(iq_idx) = single(i_raw);
        Q_flat(iq_idx) = single(q_raw);
        iq_idx   = iq_idx + 1;
        line_idx = line_idx + 1;
    end
end

N      = iq_idx - 1;
I_flat = I_flat(1:N);
Q_flat = Q_flat(1:N);
I_flat = I_flat - mean(I_flat);
Q_flat = Q_flat - mean(Q_flat);

fprintf('  IQ samples  : %d  (%.2f ms)\n', N, N/Fs*1000);

%% ----------------------------------------------------------
%  STAGE 2: ENVELOPE
%% ----------------------------------------------------------
fprintf('\nStage 2: Envelope...\n');
env     = sqrt(I_flat.^2 + Q_flat.^2);
env_max = max(env);
env_mean= mean(env);
fprintf('  min=%.1f  max=%.1f  mean=%.2f\n', min(env), env_max, env_mean);

%% ----------------------------------------------------------
%  STAGE 3: CANDIDATE WINDOWS
%  Simple block energy threshold — no CFAR
%  Keeps any block whose mean envelope exceeds threshold
%% ----------------------------------------------------------
fprintf('\nStage 3: Candidate windows...\n');

BLOCK_SIZE   = 256;
energy_floor = ENERGY_THRESH_FRAC * env_max;

n_blocks     = floor(N / BLOCK_SIZE);
blk_mean_env = zeros(n_blocks, 1, 'single');
for b = 1:n_blocks
    idx = (b-1)*BLOCK_SIZE + 1 : b*BLOCK_SIZE;
    blk_mean_env(b) = mean(env(idx));
end

det_blocks = blk_mean_env > energy_floor;

% Cluster adjacent detected blocks → candidate windows
GAP_BLKS    = 8;
cand_starts = [];
cand_ends   = [];
det_idx     = find(det_blocks);

if ~isempty(det_idx)
    seg_s = det_idx(1);
    seg_e = det_idx(1);
    for i = 2:length(det_idx)
        if det_idx(i) - det_idx(i-1) > GAP_BLKS
            cs = max(1,  (seg_s-1)*BLOCK_SIZE + 1);
            ce = min(N,   seg_e   *BLOCK_SIZE + MSG_SAMP + PREAMBLE_SAMP);
            cand_starts(end+1) = cs; %#ok
            cand_ends(end+1)   = ce; %#ok
            seg_s = det_idx(i);
        end
        seg_e = det_idx(i);
    end
    cs = max(1,  (seg_s-1)*BLOCK_SIZE + 1);
    ce = min(N,   seg_e   *BLOCK_SIZE + MSG_SAMP + PREAMBLE_SAMP);
    cand_starts(end+1) = cs;
    cand_ends(end+1)   = ce;
end

fprintf('  Energy threshold    : %.1f (%.0f%% of max)\n', ...
        energy_floor, ENERGY_THRESH_FRAC*100);
fprintf('  Detected blocks     : %d / %d\n', sum(det_blocks), n_blocks);
fprintf('  Candidate windows   : %d\n', length(cand_starts));

% If still 0 candidates, scan everything
if isempty(cand_starts)
    fprintf('  WARNING: 0 candidates. Scanning full signal.\n');
    cand_starts = 1;
    cand_ends   = N;
end

%% ----------------------------------------------------------
%  STAGE 4: PREAMBLE MATCHED FILTER
%  ADS-B preamble template at 6.144 MHz (49 samples)
%  Pulses at: 0-0.5us, 1-1.5us, 3.5-4us, 4.5-5us
%% ----------------------------------------------------------
fprintf('\nStage 4: Preamble matched filter...\n');

tmpl = zeros(1, PREAMBLE_SAMP);
pulses_us = [0.0 0.5; 1.0 1.5; 3.5 4.0; 4.5 5.0];
for p = 1:4
    i0 = max(1,             floor(pulses_us(p,1)*1e-6*Fs) + 1);
    i1 = min(PREAMBLE_SAMP, floor(pulses_us(p,2)*1e-6*Fs));
    if i0 <= i1
        tmpl(i0:i1) = 1;
    end
end
tmpl_norm = norm(tmpl);

fprintf('  Template ON indices: ');
fprintf('%d ', find(tmpl));
fprintf('\n');

peak_samples = [];
peak_scores  = [];
last_peak    = -MIN_GAP_SAMP;

for ci = 1:length(cand_starts)
    cs      = cand_starts(ci);
    ce      = cand_ends(ci);
    if ce > N, ce = N; end
    win_len = ce - cs + 1;
    if win_len < PREAMBLE_SAMP + 10, continue; end

    win_env = double(env(cs:ce))';
    n_valid = win_len - PREAMBLE_SAMP + 1;

    % Compute normalized MF score at every position
    xc       = xcorr(win_env, double(tmpl));
    mf_raw   = real(xc(PREAMBLE_SAMP : PREAMBLE_SAMP + n_valid - 1));
    local_e  = conv(win_env.^2, ones(1, PREAMBLE_SAMP), 'valid');
    local_e  = max(local_e, 1e-10);
    mf_score = mf_raw ./ (sqrt(local_e) .* tmpl_norm + 1e-10);

    % Find all positions above threshold
    above = find(mf_score > MF_THRESH);
    if isempty(above), continue; end

    % Cluster threshold crossings, keep best peak per cluster
    seg_s = above(1);
    seg_e = above(1);
    for i = 2:length(above)
        if above(i) - above(i-1) > 10
            [best_sc, best_off] = max(mf_score(seg_s:seg_e));
            k_gl = cs + seg_s + best_off - 2;
            if k_gl >= 1 && k_gl <= N && (k_gl - last_peak) >= MIN_GAP_SAMP
                peak_samples(end+1) = k_gl;  %#ok
                peak_scores(end+1)  = best_sc; %#ok
                last_peak = k_gl;
            end
            seg_s = above(i);
        end
        seg_e = above(i);
    end
    [best_sc, best_off] = max(mf_score(seg_s:seg_e));
    k_gl = cs + seg_s + best_off - 2;
    if k_gl >= 1 && k_gl <= N && (k_gl - last_peak) >= MIN_GAP_SAMP
        peak_samples(end+1) = k_gl;
        peak_scores(end+1)  = best_sc;
        last_peak = k_gl;
    end
end

fprintf('  MF threshold        : %.2f\n', MF_THRESH);
fprintf('  Preamble detections : %d\n', length(peak_samples));

%% ----------------------------------------------------------
%  STAGE 5-7: BIT DECODE + CRC + FIELD DECODE
%% ----------------------------------------------------------
fprintf('\nStage 5-7: Decoding messages...\n\n');

% CRC-24 polynomial = 0xFFF409 = 16773129 decimal
CRC_POLY = 16773129;

% AIS charset for flight ID decoding
AIS = '?ABCDEFGHIJKLMNOPQRSTUVWXYZ????? ???????????????0123456789??????';

n_good = 0;
n_bad  = 0;

% Result storage (preallocate for 500 messages)
MAX_MSG      = 500;
res_icao     = zeros(1, MAX_MSG, 'uint32');
res_df       = zeros(1, MAX_MSG);
res_metype   = zeros(1, MAX_MSG);
res_time_us  = zeros(1, MAX_MSG);
res_alt      = nan(1, MAX_MSG);
res_lat      = nan(1, MAX_MSG);
res_lon      = nan(1, MAX_MSG);
res_vel      = nan(1, MAX_MSG);
res_hdg      = nan(1, MAX_MSG);
res_vr       = nan(1, MAX_MSG);
res_sq       = nan(1, MAX_MSG);
res_flight   = cell(1, MAX_MSG);
res_desc     = cell(1, MAX_MSG);
res_hex      = cell(1, MAX_MSG);
res_mfscore  = zeros(1, MAX_MSG);

for di = 1:length(peak_samples)

    k0     = peak_samples(di);
    k_data = k0 + PREAMBLE_SAMP;
    k_end  = k_data + MSG_BITS * BIT_SAMP - 1;
    if k_end > N, continue; end

    %% --- Decode 112 bits via PPM ---
    bits = zeros(1, MSG_BITS);
    for b = 1:MSG_BITS
        kb = k_data + (b-1)*BIT_SAMP;
        if kb + BIT_SAMP - 1 > N, bits(b) = 0; continue; end
        fh = mean(double(env(kb          : kb + HALF_BIT - 1)));
        sh = mean(double(env(kb+HALF_BIT : kb + BIT_SAMP  - 1)));
        if fh > sh
            bits(b) = 1;
        else
            bits(b) = 0;
        end
    end

    %% --- Pack bits into 14 bytes ---
    msg = zeros(1, 14);   % plain double array, no uint8 issues
    for B = 1:14
        bv = 0;
        for b = 1:8
            bv = bv * 2 + bits((B-1)*8 + b);
        end
        msg(B) = bv;
    end

    %% --- Determine message length ---
    df = floor(msg(1) / 8);   % top 5 bits = DF
    if df == 17 || df == 18 || df == 16 || df == 19 || df == 20 || df == 21
        msglen = 14;
    else
        msglen = 7;
    end

    %% --- CRC-24 direct polynomial (no table, no type issues) ---
    % Compute over first (msglen-3) bytes
    crc_val = 0;
    for i = 1:(msglen-3)
        crc_val = bitxor(crc_val, msg(i) * 65536);   % shift left 16
        for j = 1:8
            if crc_val >= 8388608   % 0x800000
                crc_val = bitxor(crc_val * 2, CRC_POLY);
            else
                crc_val = crc_val * 2;
            end
            crc_val = bitand(crc_val, 16777215);   % keep 24 bits
        end
    end
    crc_val = bitand(crc_val, 16777215);

    % Received CRC = last 3 bytes
    crc_rx = msg(msglen-2)*65536 + msg(msglen-1)*256 + msg(msglen);

    if crc_val ~= crc_rx
        n_bad = n_bad + 1;
        continue;
    end

    n_good = n_good + 1;
    if n_good > MAX_MSG
        fprintf('Result buffer full (%d). Increase MAX_MSG.\n', MAX_MSG);
        break;
    end

    %% --- Build raw hex string ---
    hex_str = '';
    for B = 1:msglen
        hex_str = [hex_str sprintf('%02X', msg(B))]; %#ok
    end

    %% --- Decode ADS-B fields ---
    icao     = 0;
    metype   = 0;
    mesub    = 0;
    altitude = NaN;
    lat_raw  = NaN;
    lon_raw  = NaN;
    velocity = NaN;
    heading  = NaN;
    vr       = NaN;
    squawk   = NaN;
    flight   = '';
    desc     = '';

    % ICAO address from bytes 2,3,4
    if df == 17 || df == 18 || df == 11
        icao = msg(2)*65536 + msg(3)*256 + msg(4);
    end

    if df == 17 || df == 18

        metype = floor(msg(5) / 8);
        mesub  = mod(msg(5), 8);

        if metype >= 1 && metype <= 4
            %% Aircraft Identification
            desc = 'Aircraft ID';
            c = zeros(1,8);
            c(1) = floor(msg(6) / 4);
            c(2) = mod(msg(6),4)*16 + floor(msg(7)/16);
            c(3) = mod(msg(7),16)*4 + floor(msg(8)/64);
            c(4) = mod(msg(8), 64);
            c(5) = floor(msg(9) / 4);
            c(6) = mod(msg(9),4)*16 + floor(msg(10)/16);
            c(7) = mod(msg(10),16)*4 + floor(msg(11)/64);
            c(8) = mod(msg(11), 64);
            flight = '';
            for ci = 1:8
                idx2 = c(ci) + 1;
                if idx2 >= 1 && idx2 <= length(AIS)
                    flight = [flight AIS(idx2)]; %#ok
                end
            end
            flight = strtrim(flight);

        elseif metype >= 9 && metype <= 18
            %% Airborne Position
            desc = 'Airborne Position';
            % AC12 altitude field
            ac12  = mod(msg(6),16)*16 + floor(msg(7)/16);
            % Re-extract properly: bits 41-52 of message
            % msg(6) bits 3:0 and msg(7) bits 7:4
            ac12_full = mod(msg(6),16)*256 + msg(7);
            % Q bit is bit 4 of ac12 field (bit 48 of msg)
            q_bit = floor(mod(ac12_full, 32) / 16);
            if q_bit == 1
                n_alt    = floor(ac12_full / 32) * 16 + mod(ac12_full, 16);
                altitude = n_alt * 25 - 1000;
            end
            % CPR lat/lon (17 bits each)
            lat_raw = mod(msg(7),4)*32768 + msg(8)*128 + floor(msg(9)/2);
            lon_raw = mod(msg(9),2)*65536 + msg(10)*256 + msg(11);

        elseif metype >= 5 && metype <= 8
            %% Surface Position
            desc    = 'Surface Position';
            lat_raw = mod(msg(7),4)*32768 + msg(8)*128 + floor(msg(9)/2);
            lon_raw = mod(msg(9),2)*65536 + msg(10)*256 + msg(11);

        elseif metype == 19 && (mesub == 1 || mesub == 2)
            %% Airborne Velocity
            desc   = 'Airborne Velocity';
            ew_dir = floor(mod(msg(6),8) / 4);
            ew_vel = mod(msg(6),4)*256 + msg(7);
            ns_dir = floor(msg(8) / 128);
            ns_vel = mod(msg(8),128)*8 + floor(msg(9)/32);
            ew_v   = ew_vel; if ew_dir == 1, ew_v = -ew_v; end
            ns_v   = ns_vel; if ns_dir == 1, ns_v = -ns_v; end
            velocity = sqrt(ew_v^2 + ns_v^2);
            heading  = mod(atan2(ew_v, ns_v)*180/pi, 360);
            vr_sign  = floor(mod(msg(9),16) / 8);
            vr_val   = mod(msg(9),8)*64 + floor(msg(10)/4);
            vr       = vr_val * 64;
            if vr_sign == 1, vr = -vr; end

        elseif metype == 19 && (mesub == 3 || mesub == 4)
            desc = 'Airborne Velocity (TAS)';
            if floor(mod(msg(6),8)/4) == 1
                hdg_raw = mod(msg(6),4)*32 + floor(msg(7)/8);
                heading = hdg_raw * 360 / 128;
            end

        else
            desc = sprintf('DF%d metype=%d sub=%d', df, metype, mesub);
        end

    elseif df == 11
        desc = 'All Call Reply';

    elseif df == 4 || df == 20
        desc = sprintf('Altitude Reply DF%d', df);
        % AC13 field
        ac13 = mod(msg(3),32)*64 + floor(mod(msg(4),256)/2);
        q_bit = floor(mod(msg(4),32)/16);
        if q_bit == 1
            altitude = ac13 * 25 - 1000;
        end

    elseif df == 5 || df == 21
        % Squawk decode
        a_sq = floor(mod(msg(4),256)/128)*4 + mod(msg(3),4)*... 
               0 + floor(mod(msg(3),16)/8);
        % Simplified: extract 4 octal digits
        c1 = floor(msg(3)/128);
        a1 = mod(floor(msg(3)/64),2);
        c2 = mod(floor(msg(3)/32),2);
        a2 = mod(floor(msg(3)/16),2);
        c4 = mod(floor(msg(3)/8),2);
        a4 = mod(floor(msg(3)/4),2);
        b1 = mod(floor(msg(4)/128),2);
        d1 = mod(floor(msg(4)/64),2);
        b2 = mod(floor(msg(4)/32),2);
        d2 = mod(floor(msg(4)/16),2);
        b4 = mod(floor(msg(4)/8),2);
        d4 = mod(floor(msg(4)/4),2);
        A  = a4*4 + a2*2 + a1;
        B  = b4*4 + b2*2 + b1;
        C  = c4*4 + c2*2 + c1;
        D  = d4*4 + d2*2 + d1;
        squawk = A*1000 + B*100 + C*10 + D;
        desc   = sprintf('Identity Reply DF%d Squawk=%04d', df, squawk);

    else
        desc = sprintf('DF%d', df);
    end

    %% --- Store ---
    res_icao(n_good)    = icao;
    res_df(n_good)      = df;
    res_metype(n_good)  = metype;
    res_time_us(n_good) = k0 / Fs * 1e6;
    res_alt(n_good)     = altitude;
    res_lat(n_good)     = lat_raw;
    res_lon(n_good)     = lon_raw;
    res_vel(n_good)     = velocity;
    res_hdg(n_good)     = heading;
    res_vr(n_good)      = vr;
    res_sq(n_good)      = squawk;
    res_flight{n_good}  = flight;
    res_desc{n_good}    = desc;
    res_hex{n_good}     = hex_str;
    res_mfscore(n_good) = peak_scores(di);

    %% --- Print ---
    fprintf('--------------------------------------------------\n');
    fprintf('  Msg #%-4d  T=%.2f us  k=%d\n', n_good, res_time_us(n_good), k0);
    fprintf('  Raw      : %s\n', hex_str);
    fprintf('  DF       : %d\n', df);
    fprintf('  ICAO     : %06X\n', icao);
    fprintf('  Type     : %s\n', desc);
    fprintf('  Score    : %.3f\n', peak_scores(di));
    if ~isempty(flight)
        fprintf('  Flight   : %s\n', flight);
    end
    if ~isnan(altitude)
        fprintf('  Altitude : %d ft\n', round(altitude));
    end
    if ~isnan(lat_raw)
        fprintf('  CPR Lat  : %d   CPR Lon : %d\n', round(lat_raw), round(lon_raw));
    end
    if ~isnan(velocity)
        fprintf('  Speed    : %.1f kt   Hdg : %.1f deg\n', velocity, heading);
    end
    if ~isnan(vr)
        fprintf('  Vert Rate: %d fpm\n', round(vr));
    end
    if ~isnan(squawk)
        fprintf('  Squawk   : %04d\n', round(squawk));
    end

end  % message loop

%% ----------------------------------------------------------
%  SUMMARY
%% ----------------------------------------------------------
fprintf('\n=======================================================\n');
fprintf('  SUMMARY\n');
fprintf('=======================================================\n');
fprintf('  Preamble detections : %d\n', length(peak_samples));
fprintf('  CRC PASS            : %d\n', n_good);
fprintf('  CRC FAIL            : %d\n', n_bad);
if length(peak_samples) > 0
    fprintf('  Pass rate           : %.1f%%\n', ...
            100*n_good/length(peak_samples));
end

if n_good > 0
    unique_icao = unique(res_icao(1:n_good));
    fprintf('  Unique aircraft     : %d\n\n', length(unique_icao));
    fprintf('  %-8s  %-10s  %s\n', 'ICAO', 'Flight', 'Messages');
    fprintf('  %-8s  %-10s  %s\n', '------', '------', '--------');
    for i = 1:length(unique_icao)
        ic   = unique_icao(i);
        nmsg = sum(res_icao(1:n_good) == ic);
        fname = '';
        for j = 1:n_good
            if res_icao(j) == ic && ~isempty(res_flight{j})
                fname = res_flight{j};
                break;
            end
        end
        fprintf('  %06X   %-10s  %d\n', ic, fname, nmsg);
    end
end
fprintf('=======================================================\n\n');

%% ----------------------------------------------------------
%  PLOT
%% ----------------------------------------------------------
t_ms = (0:N-1) / Fs * 1000;

figure('Name','ADS-B Decoder','Position',[50 50 1400 400]);
plot(t_ms, double(env), 'Color',[0.4 0.6 1.0], 'LineWidth', 0.5);
hold on;

if ~isempty(peak_samples)
    env_pk = max(double(env));
    for i = 1:length(peak_samples)
        plot([1 1]*peak_samples(i)/Fs*1000, [0 env_pk], ...
             'r--', 'LineWidth', 0.8);
    end
    plot(peak_samples/Fs*1000, double(env(peak_samples)), ...
         'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
end

xlabel('Time (ms)');
ylabel('Envelope |IQ|');
title(sprintf('ADS-B Decoder — %d bursts detected, %d CRC-valid messages', ...
      length(peak_samples), n_good));
grid on;

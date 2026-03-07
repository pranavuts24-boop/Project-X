%% =========================================================
%  ADS-B DIAGNOSTIC SCRIPT — MATLAB 2015
%  Run this BEFORE the decoder to find exactly where
%  detection is failing.
%
%  Set filename below and press Run.
%% =========================================================

clc; clear; close all;

%% --- CHANGE THIS ---
filename = 'adsb_data.txt';
%% -------------------

Fs            = 6.144e6;
FRAME_LEN     = 2050;
HEADER_LEN    = 2;
PAYLOAD_LEN   = 2048;
PREAMBLE_SAMP = 49;
BIT_SAMP      = 6;
HALF_BIT      = 3;

fprintf('=======================================================\n');
fprintf('  ADS-B DIAGNOSTIC\n');
fprintf('=======================================================\n\n');

%% ----------------------------------------------------------
%  STEP 1: Read raw file, show first 20 lines
%% ----------------------------------------------------------
fprintf('--- STEP 1: Raw file inspection ---\n');

fid = fopen(filename, 'r');
if fid == -1
    error('Cannot open: %s', filename);
end
raw_lines = textscan(fid, '%s', 'Delimiter', '\n', 'WhiteSpace', '');
fclose(fid);
raw_lines   = raw_lines{1};
total_lines = length(raw_lines);

fprintf('Total lines in file : %d\n', total_lines);
fprintf('Expected (~6337 frames x 2050) : ~12992050\n\n');
fprintf('First 10 lines of file:\n');
for k = 1:min(10, total_lines)
    fprintf('  Line %2d: [%s]\n', k, raw_lines{k});
end
fprintf('\n');

% Check line 3 onwards (first IQ sample after 2 header lines)
fprintf('Lines 3-5 (first IQ samples after header):\n');
for k = 3:min(5, total_lines)
    fprintf('  Line %2d: [%s]\n', k, raw_lines{k});
end
fprintf('\n');

%% ----------------------------------------------------------
%  STEP 2: Parse first frame only, show decoded IQ values
%% ----------------------------------------------------------
fprintf('--- STEP 2: Parse first frame ---\n');

% Parse first 2050 lines
n_parse = min(2050, total_lines);
raw_vals = zeros(n_parse, 1, 'uint32');
parse_ok = true;

for k = 1:n_parse
    ln = strtrim(raw_lines{k});
    if isempty(ln)
        raw_vals(k) = uint32(0);
    else
        try
            raw_vals(k) = uint32(hex2dec(ln));
        catch
            fprintf('  WARNING: Cannot parse line %d: [%s]\n', k, ln);
            parse_ok = false;
        end
    end
end

if ~parse_ok
    fprintf('\n  *** Some lines failed to parse as hex. Check file format. ***\n\n');
end

% Show header values
fprintf('Header line 1 (raw uint32): 0x%08X = %u\n', raw_vals(1), raw_vals(1));
fprintf('Header line 2 (raw uint32): 0x%08X = %u\n', raw_vals(2), raw_vals(2));
fprintf('\n');

% Parse first 10 IQ samples from first frame
fprintf('First 10 IQ samples (lines 3-12):\n');
fprintf('  %-6s  %-10s  %-8s  %-8s  %-8s  %-8s\n', ...
        'Line', 'HexWord', 'Q_raw', 'I_raw', 'Q_int16', 'I_int16');
for k = 3:min(12, n_parse)
    word  = raw_vals(k);
    q_raw = double(bitshift(word, -16));
    i_raw = double(bitand(word, uint32(65535)));
    q_s   = q_raw; if q_s >= 32768, q_s = q_s - 65536; end
    i_s   = i_raw; if i_s >= 32768, i_s = i_s - 65536; end
    fprintf('  %-6d  %08X    %-8.0f  %-8.0f  %-8.0f  %-8.0f\n', ...
            k, word, q_raw, i_raw, q_s, i_s);
end
fprintf('\n');

%% ----------------------------------------------------------
%  STEP 3: Parse ALL IQ, check signal statistics
%% ----------------------------------------------------------
fprintf('--- STEP 3: Full IQ parse and signal statistics ---\n');

n_full   = floor(total_lines / FRAME_LEN);
leftover = total_lines - n_full * FRAME_LEN;
n_partial= max(0, leftover - HEADER_LEN);
n_total  = n_full * PAYLOAD_LEN + n_partial;

fprintf('Full frames    : %d\n', n_full);
fprintf('Leftover lines : %d\n', leftover);
fprintf('Total IQ samp  : %d\n', n_total);

% Parse all
raw_all = zeros(total_lines, 1, 'uint32');
for k = 1:total_lines
    ln = strtrim(raw_lines{k});
    if ~isempty(ln)
        raw_all(k) = uint32(hex2dec(ln));
    end
end

I_flat = zeros(n_total, 1, 'single');
Q_flat = zeros(n_total, 1, 'single');
iq_idx = 1;
line_idx = 1;
for f = 1:n_full
    line_idx = line_idx + HEADER_LEN;
    for k = 1:PAYLOAD_LEN
        word  = raw_all(line_idx);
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
        word  = raw_all(line_idx);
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
N = iq_idx - 1;
I_flat = I_flat(1:N);
Q_flat = Q_flat(1:N);

fprintf('\nI statistics (before DC removal):\n');
fprintf('  min=%.0f  max=%.0f  mean=%.2f  std=%.2f\n', ...
        min(I_flat), max(I_flat), mean(I_flat), std(I_flat));
fprintf('Q statistics (before DC removal):\n');
fprintf('  min=%.0f  max=%.0f  mean=%.2f  std=%.2f\n\n', ...
        min(Q_flat), max(Q_flat), mean(Q_flat), std(Q_flat));

% DC removal
I_flat = I_flat - mean(I_flat);
Q_flat = Q_flat - mean(Q_flat);

% Envelope
env = sqrt(I_flat.^2 + Q_flat.^2);

fprintf('Envelope statistics:\n');
fprintf('  min=%.1f  max=%.1f  mean=%.2f  std=%.2f\n\n', ...
        min(env), max(env), mean(env), std(env));

% Check if envelope is all zeros or constant
if max(env) < 1
    fprintf('  *** PROBLEM: Envelope is near zero. IQ data may be all zeros.\n');
    fprintf('      Check if file is parsed correctly (hex format, word layout).\n\n');
elseif std(env) < 0.1 * mean(env)
    fprintf('  *** WARNING: Very low variation in envelope. May be noise only.\n\n');
else
    fprintf('  Envelope looks healthy. Signal present.\n\n');
end

%% ----------------------------------------------------------
%  STEP 4: CFAR block energy — see what threshold gives
%% ----------------------------------------------------------
fprintf('--- STEP 4: Energy CFAR analysis ---\n');

BLOCK_SIZE  = 256;
CFAR_TRAIN  = 16;
CFAR_GUARD  = 4;
HALF        = CFAR_TRAIN + CFAR_GUARD;

n_blocks   = floor(N / BLOCK_SIZE);
blk_energy = zeros(n_blocks, 1);
for b = 1:n_blocks
    idx = (b-1)*BLOCK_SIZE + 1 : b*BLOCK_SIZE;
    blk_energy(b) = mean(env(idx).^2);
end

fprintf('Block energy statistics (%d blocks):\n', n_blocks);
fprintf('  min=%.1f  max=%.1f  mean=%.2f  median=%.2f\n\n', ...
        min(blk_energy), max(blk_energy), mean(blk_energy), median(blk_energy));

% Try multiple CFAR thresholds and count detections
thresh_list = [3 5 6 8 10 12 15];
fprintf('  CFAR_DB  |  Detected blocks  |  Candidate windows\n');
fprintf('  -------  |  ---------------  |  ------------------\n');

for ti = 1:length(thresh_list)
    thr = thresh_list(ti);
    thr_lin = 10^(thr/10);
    det = false(n_blocks, 1);
    for b = HALF+1 : n_blocks-HALF
        lt = blk_energy(b-HALF : b-CFAR_GUARD-1);
        rt = blk_energy(b+CFAR_GUARD+1 : b+HALF);
        ne = mean([lt; rt]);
        if blk_energy(b) > thr_lin * ne
            det(b) = true;
        end
    end
    det_i = find(det);
    % Count windows
    n_win = 0;
    if ~isempty(det_i)
        n_win = 1;
        for i = 2:length(det_i)
            if det_i(i) - det_i(i-1) > 6
                n_win = n_win + 1;
            end
        end
    end
    fprintf('  %7d  |  %15d  |  %d\n', thr, sum(det), n_win);
end
fprintf('\n');

%% ----------------------------------------------------------
%  STEP 5: Preamble template — show what it looks like
%% ----------------------------------------------------------
fprintf('--- STEP 5: Preamble template check ---\n');

tmpl = zeros(1, PREAMBLE_SAMP);
pulses_us = [0.0 0.5; 1.0 1.5; 3.5 4.0; 4.5 5.0];
for p = 1:4
    i0 = max(1,             floor(pulses_us(p,1)*1e-6*Fs) + 1);
    i1 = min(PREAMBLE_SAMP, floor(pulses_us(p,2)*1e-6*Fs));
    tmpl(i0:i1) = 1;
end

fprintf('Template (49 samples, 1=pulse, 0=gap):\n  ');
fprintf('%d', tmpl);
fprintf('\n');
fprintf('Pulse ON  sample indices: ');
fprintf('%d ', find(tmpl));
fprintf('\n');
fprintf('Norm of template: %.4f\n\n', norm(tmpl));

%% ----------------------------------------------------------
%  STEP 6: Scan envelope manually — check if ANY preamble-
%  like pattern exists anywhere in the signal
%% ----------------------------------------------------------
fprintf('--- STEP 6: Manual preamble scan (raw scores) ---\n');

tmpl_norm = norm(tmpl);

% Scan first 500000 samples to find best score
scan_len  = min(500000, N - PREAMBLE_SAMP);
best_score = 0;
best_k     = 1;
top_scores = zeros(1, 20);
top_k      = zeros(1, 20);

for k = 1:100:scan_len    % step 100 for speed in diagnostic
    win  = env(k : k+PREAMBLE_SAMP-1)';
    raw  = sum(win .* tmpl);
    le   = sum(win.^2);
    sc   = raw / (sqrt(le) * tmpl_norm + 1e-10);
    if sc > best_score
        best_score = sc;
        best_k     = k;
    end
end

fprintf('Scanning first %d samples (step=100)...\n', scan_len);
fprintf('Best score found : %.4f  at sample %d\n', best_score, best_k);
fprintf('\n');

% Now do a fine scan ±5000 around best_k
fine_start = max(1, best_k - 5000);
fine_end   = min(N - PREAMBLE_SAMP, best_k + 5000);
best_score2 = 0;
best_k2     = fine_start;
all_scores  = zeros(1, fine_end - fine_start + 1);

for k = fine_start:fine_end
    win  = env(k : k+PREAMBLE_SAMP-1)';
    raw  = sum(win .* tmpl);
    le   = sum(win.^2);
    sc   = raw / (sqrt(le) * tmpl_norm + 1e-10);
    all_scores(k - fine_start + 1) = sc;
    if sc > best_score2
        best_score2 = sc;
        best_k2     = k;
    end
end

fprintf('Fine scan around best region:\n');
fprintf('  Best score : %.4f  at sample %d\n', best_score2, best_k2);
fprintf('  Time       : %.2f us\n', best_k2/Fs*1e6);

if best_score2 > 0.45
    fprintf('  STATUS: GOOD — preamble found above threshold 0.45\n');
    fprintf('          Decoder should detect this. Check CFAR is not blocking it.\n');
elseif best_score2 > 0.30
    fprintf('  STATUS: WEAK — best score %.4f is below 0.45 threshold\n', best_score2);
    fprintf('          Try lowering MF_THRESH to %.2f in the decoder\n', best_score2 - 0.03);
else
    fprintf('  STATUS: NO PREAMBLE FOUND in first %d samples\n', scan_len);
    fprintf('  Possible causes:\n');
    fprintf('    1. IQ word layout wrong (try swapping I and Q)\n');
    fprintf('    2. Signal uses different sample rate\n');
    fprintf('    3. No ADS-B signal in this file segment\n');
end
fprintf('\n');

%% ----------------------------------------------------------
%  STEP 7: Try swapped IQ — maybe Q is in lower 16 bits
%% ----------------------------------------------------------
fprintf('--- STEP 7: Try SWAPPED IQ (I=upper, Q=lower) ---\n');

I_swap = zeros(n_total, 1, 'single');
Q_swap = zeros(n_total, 1, 'single');
iq_idx = 1;
line_idx = 1;
for f = 1:n_full
    line_idx = line_idx + HEADER_LEN;
    for k = 1:PAYLOAD_LEN
        word  = raw_all(line_idx);
        i_raw = double(bitshift(word, -16));   % SWAPPED
        q_raw = double(bitand(word, uint32(65535)));
        if i_raw >= 32768, i_raw = i_raw - 65536; end
        if q_raw >= 32768, q_raw = q_raw - 65536; end
        I_swap(iq_idx) = single(i_raw);
        Q_swap(iq_idx) = single(q_raw);
        iq_idx   = iq_idx + 1;
        line_idx = line_idx + 1;
    end
end
I_swap = I_swap(1:N) - mean(I_swap(1:N));
Q_swap = Q_swap(1:N) - mean(Q_swap(1:N));
env_swap = sqrt(I_swap.^2 + Q_swap.^2);

best_swap = 0;
for k = 1:100:scan_len
    win  = env_swap(k : k+PREAMBLE_SAMP-1)';
    raw  = sum(win .* tmpl);
    le   = sum(win.^2);
    sc   = raw / (sqrt(le) * tmpl_norm + 1e-10);
    if sc > best_swap
        best_swap = sc;
    end
end
fprintf('Best score with SWAPPED IQ: %.4f\n', best_swap);
if best_swap > best_score2
    fprintf('  *** SWAPPED IQ gives BETTER score!\n');
    fprintf('      In the decoder, swap the bit extraction:\n');
    fprintf('      i_raw = upper 16 bits (not q_raw)\n');
    fprintf('      q_raw = lower 16 bits (not i_raw)\n\n');
else
    fprintf('  Original IQ layout is correct.\n\n');
end

%% ----------------------------------------------------------
%  STEP 8: Show envelope plot with score overlay
%% ----------------------------------------------------------
fprintf('--- STEP 8: Generating diagnostic plots ---\n');

t_ms = (0:N-1)/Fs*1000;

% Plot 1: Full envelope
figure('Name','Diagnostic: Full Envelope','Position',[50 50 1400 300]);
plot(t_ms, env, 'b', 'LineWidth', 0.5);
xlabel('Time (ms)'); ylabel('|IQ|');
title(sprintf('Envelope — %s  (N=%d samples)', filename, N));
grid on;

% Plot 2: Block energies
figure('Name','Diagnostic: Block Energy','Position',[50 400 1400 300]);
t_blk = ((0:n_blocks-1) * BLOCK_SIZE + BLOCK_SIZE/2) / Fs * 1000;
semilogy(t_blk, blk_energy, 'b', 'LineWidth', 0.8);
xlabel('Time (ms)'); ylabel('Mean block power');
title('Block Energy (log scale) — CFAR input');
grid on;

% Plot 3: Fine score around best region
figure('Name','Diagnostic: MF Score Near Best','Position',[50 750 1000 300]);
t_fine = (fine_start:fine_end) / Fs * 1e6;
plot(t_fine, all_scores, 'b', 'LineWidth', 1.0);
hold on;
plot([t_fine(1) t_fine(end)], [0.45 0.45], 'r--', 'LineWidth', 1.5);
plot([t_fine(1) t_fine(end)], [0.35 0.35], 'g--', 'LineWidth', 1.0);
xlabel('Time (us)'); ylabel('Normalized MF score');
title(sprintf('MF Score near best region (peak=%.4f at sample %d)', ...
      best_score2, best_k2));
legend('MF score', 'Threshold 0.45', 'Threshold 0.35');
grid on;

% Plot 4: Envelope zoom around best preamble candidate
if best_k2 + 800 <= N
    figure('Name','Diagnostic: Zoom at Best Candidate','Position',[50 1100 900 300]);
    k_zoom = best_k2 - 20 : best_k2 + 800;
    k_zoom = k_zoom(k_zoom >= 1 & k_zoom <= N);
    t_zoom = k_zoom / Fs * 1e6;
    plot(t_zoom, env(k_zoom), 'b', 'LineWidth', 1.2);
    hold on;
    % Mark preamble region
    plot([best_k2 best_k2]/Fs*1e6, [0 max(env(k_zoom))], 'r-', 'LineWidth', 2);
    plot([(best_k2+PREAMBLE_SAMP) (best_k2+PREAMBLE_SAMP)]/Fs*1e6, ...
         [0 max(env(k_zoom))], 'g-', 'LineWidth', 1.5);
    xlabel('Time (us)'); ylabel('Envelope |IQ|');
    title(sprintf('Envelope zoom at best candidate (sample %d, score=%.4f)', ...
          best_k2, best_score2));
    legend('Envelope', 'Preamble start', 'Data start');
    grid on;
end

fprintf('\n=======================================================\n');
fprintf('  DIAGNOSTIC COMPLETE\n');
fprintf('  Check the output above and the 4 figures.\n');
fprintf('  Key things to look for:\n');
fprintf('    1. Are I/Q values non-zero and in int16 range?\n');
fprintf('    2. Does the block energy plot show any spikes?\n');
fprintf('    3. What is the best MF score found?\n');
fprintf('    4. Is swapped IQ better?\n');
fprintf('=======================================================\n\n');

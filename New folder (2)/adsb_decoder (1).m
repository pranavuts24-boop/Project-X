%% =========================================================
%  ADS-B DECODER — Single File, 6.144 MHz, 16-bit Hex IQ
%
%  File format:
%    - One hex value per line
%    - Each frame = 2050 lines
%      - Lines 1–2   : header (timer, skipped)
%      - Lines 3–2050: 2048 IQ samples
%        Each line = 32-bit hex word
%        Bits 31:16 = Q sample (int16)
%        Bits 15:0  = I sample (int16)
%
%  Pipeline:
%    Stage 1 : Parse file → flat IQ array
%    Stage 2 : Compute envelope
%    Stage 3 : Energy CFAR → candidate windows
%    Stage 4 : Preamble matched filter → k_peak per burst
%    Stage 5 : PPM bit decode → 112 bits
%    Stage 6 : CRC-24 verify
%    Stage 7 : Decode fields (ICAO, DF, altitude, flight, position)
%    Stage 8 : Display results
%
%  Usage:
%    adsb_decoder('your_file.txt')
%% =========================================================

function adsb_decoder(filename)

if nargin < 1
    filename = 'adsb_data.txt';
end

%% ----------------------------------------------------------
%  PARAMETERS
%% ----------------------------------------------------------
Fs              = 6.144e6;   % sample rate Hz
US_PER_SAMPLE   = 1e6 / Fs; % ~0.1628 us per sample

% Preamble: 8 us = 49 samples at 6.144 MHz
PREAMBLE_SAMP   = round(8e-6  * Fs);   % 49
BIT_SAMP        = round(1e-6  * Fs);   % 6  (1 us per bit)
HALF_BIT        = round(0.5e-6 * Fs);  % 3  (0.5 us per half)
MSG_BITS        = 112;
MSG_SAMP        = MSG_BITS * BIT_SAMP; % 672 samples for 112 bits

MF_THRESH       = 0.45;      % preamble normalized score threshold
CFAR_THRESH_DB  = 8;         % dB above noise floor
BLOCK_SIZE      = 256;       % samples per CFAR block
CFAR_TRAIN      = 16;        % training cells each side
CFAR_GUARD      = 4;         % guard cells each side
MIN_GAP_SAMP    = round(120e-6 * Fs);  % ~737 min gap between bursts

fprintf('\n=======================================================\n');
fprintf('  ADS-B DECODER  |  Fs=%.3f MHz  |  File: %s\n', Fs/1e6, filename);
fprintf('=======================================================\n\n');

%% ----------------------------------------------------------
%  STAGE 1: PARSE FILE
%  Each line = one 32-bit hex word
%  Skip header lines (first 2 of every 2050)
%  Remaining 2048 lines per frame = IQ samples
%  Word layout: bits[31:16]=Q, bits[15:0]=I
%% ----------------------------------------------------------
fprintf('Stage 1: Parsing file...\n');

fid = fopen(filename, 'r');
if fid == -1
    error('Cannot open file: %s', filename);
end

% Read all hex lines at once
raw_lines = textscan(fid, '%s', 'Delimiter', '\n', ...
                     'WhiteSpace', '', 'EmptyValue', NaN);
fclose(fid);
raw_lines = raw_lines{1};
total_lines = length(raw_lines);
fprintf('  Total lines in file : %d\n', total_lines);

% Convert hex strings to uint32
raw_vals = zeros(total_lines, 1, 'uint32');
for k = 1:total_lines
    line = strtrim(raw_lines{k});
    if isempty(line)
        raw_vals(k) = 0;
    else
        raw_vals(k) = uint32(hex2dec(line));
    end
end
clear raw_lines;

% Extract IQ — skip header (first 2 of every 2050)
FRAME_LEN   = 2050;
HEADER_LEN  = 2;
PAYLOAD_LEN = 2048;

n_full_frames = floor(total_lines / FRAME_LEN);
leftover      = total_lines - n_full_frames * FRAME_LEN;

% Estimate total IQ samples
n_iq_from_full    = n_full_frames * PAYLOAD_LEN;
n_iq_from_partial = max(0, leftover - HEADER_LEN);
n_iq_total        = n_iq_from_full + n_iq_from_partial;

I_flat = zeros(n_iq_total, 1, 'single');
Q_flat = zeros(n_iq_total, 1, 'single');

iq_idx = 1;
line_idx = 1;

% Full frames
for f = 1:n_full_frames
    % Skip header
    line_idx = line_idx + HEADER_LEN;
    % Extract payload
    for k = 1:PAYLOAD_LEN
        word = raw_vals(line_idx);
        % Q = upper 16 bits, I = lower 16 bits
        q_raw = bitshift(word, -16);        % upper word
        i_raw = bitand(word, uint32(65535)); % lower word
        % Convert uint16 to int16 (two's complement)
        if q_raw >= 32768, q_raw = q_raw - 65536; end
        if i_raw >= 32768, i_raw = i_raw - 65536; end
        I_flat(iq_idx) = single(i_raw);
        Q_flat(iq_idx) = single(q_raw);
        iq_idx   = iq_idx + 1;
        line_idx = line_idx + 1;
    end
end

% Partial last frame
if leftover > HEADER_LEN
    line_idx = line_idx + HEADER_LEN;
    n_partial = leftover - HEADER_LEN;
    for k = 1:n_partial
        if line_idx > total_lines, break; end
        word = raw_vals(line_idx);
        q_raw = bitshift(word, -16);
        i_raw = bitand(word, uint32(65535));
        if q_raw >= 32768, q_raw = q_raw - 65536; end
        if i_raw >= 32768, i_raw = i_raw - 65536; end
        I_flat(iq_idx) = single(i_raw);
        Q_flat(iq_idx) = single(q_raw);
        iq_idx   = iq_idx + 1;
        line_idx = line_idx + 1;
    end
end

% Trim to actual count
N = iq_idx - 1;
I_flat = I_flat(1:N);
Q_flat = Q_flat(1:N);

% DC removal
I_flat = I_flat - mean(I_flat);
Q_flat = Q_flat - mean(Q_flat);

fprintf('  Frames parsed       : %d full + %d partial lines leftover\n', ...
        n_full_frames, leftover);
fprintf('  Total IQ samples    : %d  (%.2f ms)\n', N, N/Fs*1000);

%% ----------------------------------------------------------
%  STAGE 2: ENVELOPE
%% ----------------------------------------------------------
fprintf('\nStage 2: Computing envelope...\n');
env = sqrt(I_flat.^2 + Q_flat.^2);
fprintf('  Envelope range: [%.1f, %.1f]\n', min(env), max(env));

%% ----------------------------------------------------------
%  STAGE 3: ENERGY CFAR — find candidate windows
%% ----------------------------------------------------------
fprintf('\nStage 3: Energy CFAR...\n');

n_blocks    = floor(N / BLOCK_SIZE);
blk_energy  = zeros(n_blocks, 1);
for b = 1:n_blocks
    idx = (b-1)*BLOCK_SIZE + 1 : b*BLOCK_SIZE;
    blk_energy(b) = mean(env(idx).^2);
end

thresh_lin  = 10^(CFAR_THRESH_DB/10);
HALF        = CFAR_TRAIN + CFAR_GUARD;
det_blocks  = false(n_blocks, 1);

for b = HALF+1 : n_blocks-HALF
    left_idx  = b-HALF : b-CFAR_GUARD-1;
    right_idx = b+CFAR_GUARD+1 : b+HALF;
    noise_est = mean(blk_energy([left_idx right_idx]));
    if blk_energy(b) > thresh_lin * noise_est
        det_blocks(b) = true;
    end
end

% Cluster detected blocks → candidate windows
GAP_BLOCKS  = 6;
cand_starts = [];
cand_ends   = [];
det_idx     = find(det_blocks);

if ~isempty(det_idx)
    seg_s = det_idx(1);
    seg_e = det_idx(1);
    for i = 2:length(det_idx)
        if det_idx(i) - det_idx(i-1) > GAP_BLOCKS
            cand_starts(end+1) = (seg_s-1)*BLOCK_SIZE + 1; %#ok
            cand_ends(end+1)   = min(N, seg_e*BLOCK_SIZE + MSG_SAMP); %#ok
            seg_s = det_idx(i);
        end
        seg_e = det_idx(i);
    end
    cand_starts(end+1) = (seg_s-1)*BLOCK_SIZE + 1;
    cand_ends(end+1)   = min(N, seg_e*BLOCK_SIZE + MSG_SAMP);
end

fprintf('  Candidate windows   : %d\n', length(cand_starts));

%% ----------------------------------------------------------
%  STAGE 4: PREAMBLE MATCHED FILTER
%  ADS-B preamble @ 6.144 MHz (49 samples):
%    Pulse 1 : 0.0–0.5 us → samples 1–3
%    Pulse 2 : 1.0–1.5 us → samples 7–9
%    Pulse 3 : 3.5–4.0 us → samples 22–24
%    Pulse 4 : 4.5–5.0 us → samples 28–30
%% ----------------------------------------------------------
fprintf('\nStage 4: Preamble matched filter...\n');

% Build template
tmpl = zeros(1, PREAMBLE_SAMP);
pulses_us = [0.0 0.5; 1.0 1.5; 3.5 4.0; 4.5 5.0];
for p = 1:size(pulses_us,1)
    i0 = max(1,   floor(pulses_us(p,1)*1e-6*Fs) + 1);
    i1 = min(PREAMBLE_SAMP, floor(pulses_us(p,2)*1e-6*Fs));
    tmpl(i0:i1) = 1;
end
tmpl_norm = norm(tmpl);

% Scan each candidate window
peak_samples = [];
peak_scores  = [];
last_peak    = -MIN_GAP_SAMP;

for ci = 1:length(cand_starts)
    cs = cand_starts(ci);
    ce = cand_ends(ci);
    if ce - cs < PREAMBLE_SAMP, continue; end

    win_env  = env(cs:ce)';
    win_len  = length(win_env);
    n_valid  = win_len - PREAMBLE_SAMP + 1;
    if n_valid < 1, continue; end

    % Sliding dot product via xcorr (valid)
    xc       = xcorr(win_env, tmpl);
    mf_raw   = xc(PREAMBLE_SAMP : PREAMBLE_SAMP + n_valid - 1);

    % Local energy via convolution
    local_e  = conv(win_env.^2, ones(1,PREAMBLE_SAMP), 'valid');
    local_e  = max(local_e, 1e-10);

    mf_score = mf_raw ./ (sqrt(local_e) .* tmpl_norm + 1e-10);

    % Find peaks above threshold
    above    = find(mf_score > MF_THRESH);
    if isempty(above), continue; end

    % Cluster and pick best
    seg_s = above(1); seg_e = above(1);
    for i = 2:length(above)
        if above(i) - above(i-1) > 10
            [best_sc, best_off] = max(mf_score(seg_s:seg_e));
            k_global = cs + seg_s + best_off - 2;
            if (k_global - last_peak) >= MIN_GAP_SAMP
                peak_samples(end+1) = k_global; %#ok
                peak_scores(end+1)  = best_sc;  %#ok
                last_peak = k_global;
            end
            seg_s = above(i);
        end
        seg_e = above(i);
    end
    [best_sc, best_off] = max(mf_score(seg_s:seg_e));
    k_global = cs + seg_s + best_off - 2;
    if (k_global - last_peak) >= MIN_GAP_SAMP
        peak_samples(end+1) = k_global;
        peak_scores(end+1)  = best_sc;
        last_peak = k_global;
    end
end

fprintf('  Preamble detections : %d\n', length(peak_samples));

%% ----------------------------------------------------------
%  STAGE 5–7: BIT DECODE + CRC + FIELD DECODE
%% ----------------------------------------------------------
fprintf('\nStage 5-7: Decoding messages...\n\n');

n_good   = 0;
n_bad    = 0;
results  = struct();  % store decoded messages

for di = 1:length(peak_samples)
    k0 = peak_samples(di);
    k_data = k0 + PREAMBLE_SAMP;

    % Check we have enough samples for 112 bits
    k_end = k_data + MSG_BITS * BIT_SAMP - 1;
    if k_end > N
        continue;
    end

    %% --- Decode 112 bits (PPM) ---
    bits = zeros(1, MSG_BITS);
    decode_ok = true;

    for b = 1:MSG_BITS
        k_bit   = k_data + (b-1)*BIT_SAMP;
        first_h = mean(env(k_bit          : k_bit + HALF_BIT - 1));
        second_h= mean(env(k_bit+HALF_BIT : k_bit + BIT_SAMP  - 1));

        if first_h > second_h
            bits(b) = 1;
        else
            bits(b) = 0;
        end
    end

    %% --- Pack bits into bytes ---
    msg_bytes = zeros(1, 14, 'uint8');
    for B = 1:14
        byte_val = 0;
        for b = 1:8
            byte_val = byte_val*2 + bits((B-1)*8 + b);
        end
        msg_bytes(B) = uint8(byte_val);
    end

    %% --- CRC-24 verify ---
    df      = bitshift(msg_bytes(1), -3);
    if df == 17 || df == 18 || df == 11
        msglen_bits = 112;
    else
        msglen_bits = 56;
    end
    msglen_bytes = msglen_bits / 8;

    crc_computed = crc24(msg_bytes(1:msglen_bytes-3));
    crc_received = uint32(msg_bytes(msglen_bytes-2))*65536 + ...
                   uint32(msg_bytes(msglen_bytes-1))*256   + ...
                   uint32(msg_bytes(msglen_bytes));

    crc_ok = (crc_computed == crc_received);

    if ~crc_ok
        n_bad = n_bad + 1;
        continue;
    end
    n_good = n_good + 1;

    %% --- Decode message fields ---
    r = decode_adsb(msg_bytes, df, bits, k0, Fs);
    r.k_peak    = k0;
    r.time_us   = k0 / Fs * 1e6;
    r.mf_score  = peak_scores(di);
    r.crc_ok    = crc_ok;
    r.raw_hex   = sprintf('%02X', msg_bytes(1:msglen_bytes));

    results(n_good) = r;
    print_message(r);
end

%% ----------------------------------------------------------
%  SUMMARY
%% ----------------------------------------------------------
fprintf('\n=======================================================\n');
fprintf('  DECODING SUMMARY\n');
fprintf('=======================================================\n');
fprintf('  Total preamble detections : %d\n',   length(peak_samples));
fprintf('  CRC PASS                  : %d\n',   n_good);
fprintf('  CRC FAIL (discarded)      : %d\n',   n_bad);
fprintf('  Pass rate                 : %.1f%%\n', ...
        100*n_good/max(1,length(peak_samples)));

% Unique ICAO addresses seen
if n_good > 0
    all_icao = [results.icao];
    unique_icao = unique(all_icao);
    fprintf('  Unique aircraft (ICAO)    : %d\n', length(unique_icao));
    fprintf('\n  Aircraft seen:\n');
    for i = 1:length(unique_icao)
        icao_val = unique_icao(i);
        msgs_for = sum(all_icao == icao_val);
        % Find any flight name for this ICAO
        fname = '';
        for j = 1:n_good
            if results(j).icao == icao_val && ~isempty(results(j).flight)
                fname = results(j).flight;
                break;
            end
        end
        fprintf('    %06X  %-8s  %d messages\n', icao_val, fname, msgs_for);
    end
end
fprintf('=======================================================\n\n');

%% ----------------------------------------------------------
%  PLOT: Envelope + detected bursts
%% ----------------------------------------------------------
t_ms = (0:N-1) / Fs * 1000;
figure('Name','ADS-B Decoder — Envelope','Position',[50 50 1400 400]);
plot(t_ms, env, 'Color',[0.4 0.6 1.0], 'LineWidth', 0.5);
hold on;
if ~isempty(peak_samples)
    for i = 1:length(peak_samples)
        xline(peak_samples(i)/Fs*1000, 'r--', 'LineWidth', 1.0, ...
              'Alpha', 0.7);
    end
    plot(peak_samples/Fs*1000, env(peak_samples), ...
         'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
end
xlabel('Time (ms)'); ylabel('Envelope |IQ|');
title(sprintf('ADS-B Decoder: %d bursts detected, %d CRC-valid messages', ...
      length(peak_samples), n_good));
grid on;

end  % main function

%% =========================================================
%  HELPER: CRC-24
%  Generator polynomial: 0xFFF409
%% =========================================================
function crc = crc24(msg_bytes)
    POLY = uint32(16773129);   % 0xFFF409
    crc  = uint32(0);
    for i = 1:length(msg_bytes)
        crc = bitxor(crc, bitshift(uint32(msg_bytes(i)), 16));
        for j = 1:8
            if bitand(crc, uint32(8388608))  % 0x800000
                crc = bitxor(bitshift(crc,1), POLY);
            else
                crc = bitshift(crc, 1);
            end
        end
    end
    crc = bitand(crc, uint32(16777215));  % 0xFFFFFF
end

%% =========================================================
%  HELPER: DECODE ADS-B FIELDS
%% =========================================================
function r = decode_adsb(msg, df, bits, k0, Fs)
    r.df       = df;
    r.icao     = 0;
    r.flight   = '';
    r.altitude = NaN;
    r.lat_raw  = NaN;
    r.lon_raw  = NaN;
    r.velocity = NaN;
    r.heading  = NaN;
    r.vert_rate= NaN;
    r.metype   = NaN;
    r.squawk   = NaN;
    r.desc     = '';

    % ICAO from bytes 2,3,4 (for DF17,18,11)
    if df == 17 || df == 18 || df == 11
        r.icao = uint32(msg(2))*65536 + uint32(msg(3))*256 + uint32(msg(4));
    end

    if df == 17 || df == 18
        metype = bitshift(msg(5), -3);
        mesub  = bitand(msg(5), 7);
        r.metype = metype;

        %% Aircraft identification (metype 1–4)
        if metype >= 1 && metype <= 4
            r.desc = 'Aircraft ID';
            charset = '?ABCDEFGHIJKLMNOPQRSTUVWXYZ????? ???????????????0123456789??????';
            chars = zeros(1,8);
            chars(1) = bitshift(msg(6), -2);
            chars(2) = bitor(bitshift(bitand(msg(6),3), 4), bitshift(msg(7),-4));
            chars(3) = bitor(bitshift(bitand(msg(7),15),2), bitshift(msg(8),-6));
            chars(4) = bitand(msg(8), 63);
            chars(5) = bitshift(msg(9), -2);
            chars(6) = bitor(bitshift(bitand(msg(9),3),4), bitshift(msg(10),-4));
            chars(7) = bitor(bitshift(bitand(msg(10),15),2), bitshift(msg(11),-6));
            chars(8) = bitand(msg(11), 63);
            flight_str = '';
            for c = 1:8
                idx = chars(c) + 1;
                if idx >= 1 && idx <= length(charset)
                    flight_str(end+1) = charset(idx); %#ok
                end
            end
            r.flight = strtrim(flight_str);

        %% Airborne position (metype 9–18)
        elseif metype >= 9 && metype <= 18
            r.desc = 'Airborne Position';
            % Altitude (AC12 field)
            ac12 = bitor(bitshift(uint16(bitand(msg(6),255)), 4), ...
                         bitshift(uint16(msg(7)), -4));
            q_bit = bitand(ac12, 16);  % bit 4
            if q_bit
                n_alt = bitor(bitshift(bitand(ac12, uint16(65504)), -1), ...
                               bitand(ac12, uint16(15)));
                r.altitude = double(n_alt)*25 - 1000;
            end
            % CPR latitude / longitude (17 bits each)
            r.lat_raw = bitor(bitshift(uint32(bitand(msg(7),3)),  15), ...
                              bitor(bitshift(uint32(msg(8)), 7),   ...
                                    bitshift(uint32(msg(9)), -1)));
            r.lon_raw = bitor(bitshift(uint32(bitand(msg(9),1)),  16), ...
                              bitor(bitshift(uint32(msg(10)), 8),  ...
                                    uint32(msg(11))));

        %% Surface position (metype 5–8)
        elseif metype >= 5 && metype <= 8
            r.desc = 'Surface Position';
            r.lat_raw = bitor(bitshift(uint32(bitand(msg(7),3)), 15), ...
                              bitor(bitshift(uint32(msg(8)), 7), ...
                                    bitshift(uint32(msg(9)), -1)));
            r.lon_raw = bitor(bitshift(uint32(bitand(msg(9),1)), 16), ...
                              bitor(bitshift(uint32(msg(10)),8), ...
                                    uint32(msg(11))));

        %% Airborne velocity (metype 19)
        elseif metype == 19 && (mesub == 1 || mesub == 2)
            r.desc = 'Airborne Velocity';
            ew_dir = bitshift(bitand(msg(6), 4), -2);
            ew_vel = bitor(bitshift(uint16(bitand(msg(6),3)), 8), uint16(msg(7)));
            ns_dir = bitshift(msg(8), -7);
            ns_vel = bitor(bitshift(uint16(bitand(msg(8),127)), 3), ...
                           bitshift(uint16(bitand(msg(9),224)), -5));
            ew_v = double(ew_vel); if ew_dir, ew_v = -ew_v; end
            ns_v = double(ns_vel); if ns_dir, ns_v = -ns_v; end
            r.velocity  = sqrt(ew_v^2 + ns_v^2);
            r.heading   = mod(atan2(ew_v, ns_v)*180/pi, 360);
            % Vertical rate
            vr_sign = bitshift(bitand(msg(9),8), -3);
            vr_val  = bitor(bitshift(uint16(bitand(msg(9),7)),6), ...
                            bitshift(uint16(bitand(msg(10),252)),-2));
            r.vert_rate = double(vr_val)*64;
            if vr_sign, r.vert_rate = -r.vert_rate; end

        elseif metype == 19 && (mesub == 3 || mesub == 4)
            r.desc = 'Airborne Velocity (TAS)';
            if bitand(msg(6),4)
                hdg_raw = bitor(bitshift(uint16(bitand(msg(6),3)), 5), ...
                                bitshift(uint16(msg(7)), -3));
                r.heading = double(hdg_raw) * 360 / 128;
            end

        else
            r.desc = sprintf('DF17 metype=%d sub=%d', metype, mesub);
        end

    elseif df == 11
        r.desc = 'All Call Reply';
        r.icao = uint32(msg(2))*65536 + uint32(msg(3))*256 + uint32(msg(4));

    elseif df == 4 || df == 20
        r.desc = 'Altitude Reply';
        ac13  = bitor(bitor(bitshift(uint16(bitand(msg(3),31)), 6), ...
                            bitshift(uint16(bitand(msg(4),128)), -2)), ...
                      bitor(bitshift(uint16(bitand(msg(4),32)),  -1), ...
                            bitand(uint16(msg(4)), 15)));
        q_bit = bitand(msg(4), 16);
        if q_bit
            r.altitude = double(ac13)*25 - 1000;
        end
        r.desc = sprintf('Altitude Reply (DF%d)', df);

    elseif df == 5 || df == 21
        % Squawk
        a = bitor(bitor(bitshift(uint16(bitand(msg(4),128)),-5), ...
                        bitshift(uint16(bitand(msg(3),2)),0)), ...
                  bitshift(uint16(bitand(msg(3),8)),-3));
        b = bitor(bitor(bitshift(uint16(bitand(msg(4),2)),1), ...
                        bitshift(uint16(bitand(msg(4),8)),-2)), ...
                  bitshift(uint16(bitand(msg(4),32)),-5));
        c = bitor(bitor(bitshift(uint16(bitand(msg(3),1)),2), ...
                        bitshift(uint16(bitand(msg(3),4)),-1)), ...
                  bitshift(uint16(bitand(msg(3),16)),-4));
        d = bitor(bitor(bitshift(uint16(bitand(msg(4),1)),2), ...
                        bitshift(uint16(bitand(msg(4),4)),-1)), ...
                  bitshift(uint16(bitand(msg(4),16)),-4));
        r.squawk = double(a)*1000 + double(b)*100 + double(c)*10 + double(d);
        r.desc = sprintf('Identity Reply (DF%d) Squawk=%04d', df, r.squawk);

    else
        r.desc = sprintf('DF%d (not decoded)', df);
    end
end

%% =========================================================
%  HELPER: PRINT ONE MESSAGE
%% =========================================================
function print_message(r)
    fprintf('--------------------------------------------------\n');
    fprintf('  Time     : %.2f us  (sample %d)\n', r.time_us, r.k_peak);
    fprintf('  Raw hex  : %s\n',   r.raw_hex);
    fprintf('  DF       : %d\n',   r.df);
    fprintf('  ICAO     : %06X\n', r.icao);
    fprintf('  Type     : %s\n',   r.desc);
    fprintf('  MF score : %.3f\n', r.mf_score);

    if ~isempty(r.flight)
        fprintf('  Flight   : %s\n', r.flight);
    end
    if ~isnan(r.altitude)
        fprintf('  Altitude : %d ft\n', r.altitude);
    end
    if ~isnan(r.lat_raw)
        fprintf('  CPR Lat  : %d  CPR Lon: %d\n', r.lat_raw, r.lon_raw);
    end
    if ~isnan(r.velocity)
        fprintf('  Speed    : %.1f kt   Heading: %.1f deg\n', ...
                r.velocity, r.heading);
    end
    if ~isnan(r.vert_rate)
        fprintf('  Vert rate: %d fpm\n', r.vert_rate);
    end
    if ~isnan(r.squawk)
        fprintf('  Squawk   : %04d\n', r.squawk);
    end
end

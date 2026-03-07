%% =========================================================
%  ADS-B DECODER — MATLAB 2015 COMPATIBLE
%  No local functions. Everything inline.
%
%  File format:
%    One hex value per line (32-bit word)
%    Every 2050 lines = one frame
%      Line 1-2   : header (skipped)
%      Line 3-2050: 2048 IQ samples
%        Bits 31:16 = Q (int16)
%        Bits 15:0  = I (int16)
%
%  Usage: set filename below, then Run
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
PREAMBLE_SAMP  = 49;      % 8 us * 6.144 MHz
BIT_SAMP       = 6;       % 1 us * 6.144 MHz
HALF_BIT       = 3;       % 0.5 us * 6.144 MHz
MSG_BITS       = 112;
MSG_SAMP       = MSG_BITS * BIT_SAMP;   % 672 samples
MF_THRESH      = 0.45;
CFAR_DB        = 8;
BLOCK_SIZE     = 256;
CFAR_TRAIN     = 16;
CFAR_GUARD     = 4;
MIN_GAP_SAMP   = 737;     % ~120 us minimum gap

fprintf('\n=======================================================\n');
fprintf('  ADS-B DECODER  |  Fs=6.144 MHz  |  %s\n', filename);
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
raw_lines    = raw_lines{1};
total_lines  = length(raw_lines);
fprintf('  Total lines: %d\n', total_lines);

% Convert all hex strings to uint32
raw_vals = zeros(total_lines, 1, 'uint32');
for k = 1:total_lines
    ln = strtrim(raw_lines{k});
    if ~isempty(ln)
        raw_vals(k) = uint32(hex2dec(ln));
    end
end
clear raw_lines;

% Extract IQ, skip headers
n_full    = floor(total_lines / FRAME_LEN);
leftover  = total_lines - n_full * FRAME_LEN;
n_partial = max(0, leftover - HEADER_LEN);
n_total   = n_full * PAYLOAD_LEN + n_partial;

I_flat = zeros(n_total, 1, 'single');
Q_flat = zeros(n_total, 1, 'single');
iq_idx = 1;
line_idx = 1;

% Full frames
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

% Partial last frame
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

% DC removal
I_flat = I_flat - mean(I_flat);
Q_flat = Q_flat - mean(Q_flat);

fprintf('  Frames : %d full + partial\n', n_full);
fprintf('  Samples: %d  (%.2f ms)\n', N, N/Fs*1000);

%% ----------------------------------------------------------
%  STAGE 2: ENVELOPE
%% ----------------------------------------------------------
fprintf('\nStage 2: Envelope...\n');
env = sqrt(I_flat.^2 + Q_flat.^2);

%% ----------------------------------------------------------
%  STAGE 3: ENERGY CFAR
%% ----------------------------------------------------------
fprintf('\nStage 3: Energy CFAR...\n');

n_blocks   = floor(N / BLOCK_SIZE);
blk_energy = zeros(n_blocks, 1);
for b = 1:n_blocks
    idx = (b-1)*BLOCK_SIZE + 1 : b*BLOCK_SIZE;
    blk_energy(b) = mean(env(idx).^2);
end

thresh_lin = 10^(CFAR_DB/10);
HALF       = CFAR_TRAIN + CFAR_GUARD;
det_blocks = false(n_blocks, 1);

for b = HALF+1 : n_blocks-HALF
    left_train  = blk_energy(b-HALF : b-CFAR_GUARD-1);
    right_train = blk_energy(b+CFAR_GUARD+1 : b+HALF);
    noise_est   = mean([left_train; right_train]);
    if blk_energy(b) > thresh_lin * noise_est
        det_blocks(b) = true;
    end
end

% Cluster adjacent blocks into windows
GAP_BLKS    = 6;
cand_starts = [];
cand_ends   = [];
det_idx     = find(det_blocks);

if ~isempty(det_idx)
    seg_s = det_idx(1);
    seg_e = det_idx(1);
    for i = 2:length(det_idx)
        if det_idx(i) - det_idx(i-1) > GAP_BLKS
            cs = (seg_s-1)*BLOCK_SIZE + 1;
            ce = min(N, seg_e*BLOCK_SIZE + MSG_SAMP);
            cand_starts(end+1) = cs; %#ok
            cand_ends(end+1)   = ce; %#ok
            seg_s = det_idx(i);
        end
        seg_e = det_idx(i);
    end
    cs = (seg_s-1)*BLOCK_SIZE + 1;
    ce = min(N, seg_e*BLOCK_SIZE + MSG_SAMP);
    cand_starts(end+1) = cs;
    cand_ends(end+1)   = ce;
end

fprintf('  Candidate windows: %d\n', length(cand_starts));

%% ----------------------------------------------------------
%  STAGE 4: PREAMBLE MATCHED FILTER
%% ----------------------------------------------------------
fprintf('\nStage 4: Preamble matched filter...\n');

% Build 49-sample binary preamble template @ 6.144 MHz
%   Pulse 1: 0.0-0.5 us   Pulse 2: 1.0-1.5 us
%   Pulse 3: 3.5-4.0 us   Pulse 4: 4.5-5.0 us
tmpl = zeros(1, PREAMBLE_SAMP);
pulses_us = [0.0 0.5; 1.0 1.5; 3.5 4.0; 4.5 5.0];
for p = 1:4
    i0 = max(1,            floor(pulses_us(p,1)*1e-6*Fs) + 1);
    i1 = min(PREAMBLE_SAMP, floor(pulses_us(p,2)*1e-6*Fs));
    tmpl(i0:i1) = 1;
end
tmpl_norm = norm(tmpl);

peak_samples = [];
peak_scores  = [];
last_peak    = -MIN_GAP_SAMP;

for ci = 1:length(cand_starts)
    cs      = cand_starts(ci);
    ce      = cand_ends(ci);
    win_env = env(cs:ce)';
    win_len = length(win_env);
    n_valid = win_len - PREAMBLE_SAMP + 1;
    if n_valid < 1, continue; end

    % Sliding normalized matched filter
    xc       = xcorr(win_env, tmpl);
    mf_raw   = xc(PREAMBLE_SAMP : PREAMBLE_SAMP + n_valid - 1);
    local_e  = conv(win_env.^2, ones(1, PREAMBLE_SAMP), 'valid');
    local_e  = max(local_e, 1e-10);
    mf_score = real(mf_raw) ./ (sqrt(local_e) .* tmpl_norm + 1e-10);

    % Find threshold crossings
    above = find(mf_score > MF_THRESH);
    if isempty(above), continue; end

    % Cluster crossings, keep best peak per cluster
    seg_s = above(1);
    seg_e = above(1);
    for i = 2:length(above)
        if above(i) - above(i-1) > 10
            [best_sc, best_off] = max(mf_score(seg_s:seg_e));
            k_gl = cs + seg_s + best_off - 2;
            if (k_gl - last_peak) >= MIN_GAP_SAMP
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
    if (k_gl - last_peak) >= MIN_GAP_SAMP
        peak_samples(end+1) = k_gl;
        peak_scores(end+1)  = best_sc;
        last_peak = k_gl;
    end
end

fprintf('  Preamble detections: %d\n', length(peak_samples));

%% ----------------------------------------------------------
%  STAGE 5-7: BIT DECODE + CRC + FIELD DECODE
%% ----------------------------------------------------------
fprintf('\nStage 5-7: Decoding messages...\n\n');

% CRC-24 parity table (112 entries, from ADS-B standard)
CRC_TABLE = uint32([...
  0x3935ea, 0x1c9af5, 0xf1b77e, 0x78dbbf, 0xc397db, 0x9e31e9, 0xb0e2f0, 0x587178,...
  0x2c38bc, 0x161c5e, 0x0b0e2f, 0xfa7d13, 0x82c48d, 0xbe9842, 0x5f4c21, 0xd05c14,...
  0x682e0a, 0x341705, 0xe5f186, 0x72f8c3, 0xc68665, 0x9cb936, 0x4e5c9b, 0xd8d449,...
  0x939020, 0x49c810, 0x24e408, 0x127204, 0x093902, 0x049c81, 0xfdb444, 0x7eda22,...
  0x3f6d11, 0xe04c8c, 0x702646, 0x381323, 0xe3f395, 0x8e03ce, 0x4701e7, 0xdc7af7,...
  0x91c77f, 0xb719bb, 0xa476d9, 0xadc168, 0x56e0b4, 0x2b705a, 0x15b82d, 0xf52612,...
  0x7a9309, 0xc2b380, 0x6159c0, 0x30ace0, 0x185670, 0x0c2b38, 0x06159c, 0x030ace,...
  0x018567, 0xff38b7, 0x80665f, 0xbfc92b, 0xa01e91, 0xaff54c, 0x57faa6, 0x2bfd53,...
  0xea04ad, 0x8af852, 0x457c29, 0xdd4410, 0x6ea208, 0x375104, 0x1ba882, 0x0dd441,...
  0xf91024, 0x7c8812, 0x3e4409, 0xe0d800, 0x706c00, 0x383600, 0x1c1b00, 0x0e0d80,...
  0x0706c0, 0x038360, 0x01c1b0, 0x00e0d8, 0x00706c, 0x003836, 0x001c1b, 0xfff409,...
  0x000000, 0x000000, 0x000000, 0x000000, 0x000000, 0x000000, 0x000000, 0x000000,...
  0x000000, 0x000000, 0x000000, 0x000000, 0x000000, 0x000000, 0x000000, 0x000000,...
  0x000000, 0x000000, 0x000000, 0x000000, 0x000000, 0x000000, 0x000000, 0x000000]);

AIS_CHARSET = '?ABCDEFGHIJKLMNOPQRSTUVWXYZ????? ???????????????0123456789??????';

n_good  = 0;
n_bad   = 0;

% Storage for results
res_icao      = zeros(1, 500, 'uint32');
res_df        = zeros(1, 500);
res_metype    = zeros(1, 500);
res_time_us   = zeros(1, 500);
res_altitude  = nan(1, 500);
res_lat_raw   = nan(1, 500);
res_lon_raw   = nan(1, 500);
res_velocity  = nan(1, 500);
res_heading   = nan(1, 500);
res_vert_rate = nan(1, 500);
res_squawk    = nan(1, 500);
res_flight    = cell(1, 500);
res_desc      = cell(1, 500);
res_raw_hex   = cell(1, 500);
res_score     = zeros(1, 500);

for di = 1:length(peak_samples)
    k0     = peak_samples(di);
    k_data = k0 + PREAMBLE_SAMP;
    k_end  = k_data + MSG_BITS * BIT_SAMP - 1;
    if k_end > N, continue; end

    %% Decode 112 bits (PPM)
    bits = zeros(1, MSG_BITS);
    for b = 1:MSG_BITS
        kb      = k_data + (b-1)*BIT_SAMP;
        first_h = mean(env(kb          : kb + HALF_BIT - 1));
        second_h= mean(env(kb+HALF_BIT : kb + BIT_SAMP  - 1));
        if first_h > second_h
            bits(b) = 1;
        else
            bits(b) = 0;
        end
    end

    %% Pack into bytes
    msg = zeros(1, 14, 'uint8');
    for B = 1:14
        bv = uint8(0);
        for b = 1:8
            bv = bitor(bitshift(bv,1), uint8(bits((B-1)*8+b)));
        end
        msg(B) = bv;
    end

    %% Determine DF and message length
    df           = bitshift(msg(1), -3);
    if df == 17 || df == 18 || df == 16 || df == 19 || df == 20 || df == 21
        msglen_bytes = 14;
    else
        msglen_bytes = 7;
    end

    %% CRC-24 using parity table
    crc = uint32(0);
    offset = 0;
    if msglen_bytes == 7
        offset = 56; % for short messages, offset into table
    end
    for j = 1:(msglen_bytes*8 - 24)
        byte_i  = floor((j-1)/8) + 1;
        bit_i   = 7 - mod(j-1, 8);
        if bitand(msg(byte_i), uint8(bitshift(uint8(1), bit_i)))
            tbl_idx = j + offset;
            if tbl_idx >= 1 && tbl_idx <= 112
                crc = bitxor(crc, CRC_TABLE(tbl_idx));
            end
        end
    end
    crc = bitand(crc, uint32(16777215));

    crc_rx = bitor(bitor(...
        bitshift(uint32(msg(msglen_bytes-2)), 16), ...
        bitshift(uint32(msg(msglen_bytes-1)),  8)), ...
        uint32(msg(msglen_bytes)));

    if crc ~= crc_rx
        n_bad = n_bad + 1;
        continue;
    end
    n_good = n_good + 1;
    if n_good > 500
        fprintf('WARNING: result buffer full (500 msgs). Increase if needed.\n');
        break;
    end

    %% Store raw hex
    hex_str = '';
    for B = 1:msglen_bytes
        hex_str = [hex_str sprintf('%02X', msg(B))]; %#ok
    end

    %% Decode fields
    icao      = uint32(0);
    metype    = 0;
    altitude  = NaN;
    lat_raw   = NaN;
    lon_raw   = NaN;
    velocity  = NaN;
    heading   = NaN;
    vert_rate = NaN;
    squawk    = NaN;
    flight    = '';
    desc      = '';

    % ICAO address (bytes 2,3,4 for DF 11,17,18)
    if df == 17 || df == 18 || df == 11
        icao = bitor(bitor(...
            bitshift(uint32(msg(2)), 16), ...
            bitshift(uint32(msg(3)),  8)), ...
            uint32(msg(4)));
    end

    if df == 17 || df == 18
        metype = bitshift(msg(5), -3);
        mesub  = bitand(msg(5), uint8(7));

        if metype >= 1 && metype <= 4
            %% Aircraft Identification
            desc = 'Aircraft ID';
            c(1) = bitshift(msg(6), -2);
            c(2) = bitor(bitshift(bitand(msg(6), uint8(3)), 4), bitshift(msg(7),-4));
            c(3) = bitor(bitshift(bitand(msg(7),uint8(15)),2), bitshift(msg(8),-6));
            c(4) = bitand(msg(8), uint8(63));
            c(5) = bitshift(msg(9), -2);
            c(6) = bitor(bitshift(bitand(msg(9), uint8(3)),4), bitshift(msg(10),-4));
            c(7) = bitor(bitshift(bitand(msg(10),uint8(15)),2), bitshift(msg(11),-6));
            c(8) = bitand(msg(11), uint8(63));
            flight = '';
            for ci2 = 1:8
                idx2 = double(c(ci2)) + 1;
                if idx2 >= 1 && idx2 <= length(AIS_CHARSET)
                    flight = [flight AIS_CHARSET(idx2)]; %#ok
                end
            end
            flight = strtrim(flight);

        elseif metype >= 9 && metype <= 18
            %% Airborne Position
            desc = 'Airborne Position';
            % AC12 altitude
            ac12 = bitor(bitshift(uint16(bitand(msg(6), uint8(255))), 4), ...
                         bitshift(uint16(msg(7)), -4));
            q_bit = bitand(ac12, uint16(16));
            if q_bit
                n_alt    = double(bitor(bitshift(bitand(ac12, uint16(65504)), -1), ...
                                        bitand(ac12, uint16(15))));
                altitude = n_alt * 25 - 1000;
            end
            % CPR lat/lon
            lat_raw = double(bitor(bitshift(uint32(bitand(msg(7), uint8(3))), 15), ...
                             bitor(bitshift(uint32(msg(8)), 7), ...
                                   bitshift(uint32(msg(9)), -1))));
            lon_raw = double(bitor(bitshift(uint32(bitand(msg(9), uint8(1))), 16), ...
                             bitor(bitshift(uint32(msg(10)), 8), ...
                                   uint32(msg(11)))));

        elseif metype >= 5 && metype <= 8
            %% Surface Position
            desc = 'Surface Position';
            lat_raw = double(bitor(bitshift(uint32(bitand(msg(7), uint8(3))), 15), ...
                             bitor(bitshift(uint32(msg(8)), 7), ...
                                   bitshift(uint32(msg(9)), -1))));
            lon_raw = double(bitor(bitshift(uint32(bitand(msg(9), uint8(1))), 16), ...
                             bitor(bitshift(uint32(msg(10)), 8), ...
                                   uint32(msg(11)))));

        elseif metype == 19 && (mesub == 1 || mesub == 2)
            %% Airborne Velocity
            desc    = 'Airborne Velocity';
            ew_dir  = double(bitshift(bitand(msg(6), uint8(4)), -2));
            ew_vel  = double(bitor(bitshift(uint16(bitand(msg(6), uint8(3))), 8), ...
                                   uint16(msg(7))));
            ns_dir  = double(bitshift(msg(8), -7));
            ns_vel  = double(bitor(bitshift(uint16(bitand(msg(8), uint8(127))), 3), ...
                                   bitshift(uint16(bitand(msg(9), uint8(224))), -5)));
            ew_v = ew_vel; if ew_dir, ew_v = -ew_v; end
            ns_v = ns_vel; if ns_dir, ns_v = -ns_v; end
            velocity  = sqrt(ew_v^2 + ns_v^2);
            heading   = mod(atan2(ew_v, ns_v)*180/pi, 360);
            vr_sign   = double(bitshift(bitand(msg(9), uint8(8)), -3));
            vr_val    = double(bitor(bitshift(uint16(bitand(msg(9), uint8(7))), 6), ...
                                     bitshift(uint16(bitand(msg(10), uint8(252))), -2)));
            vert_rate = vr_val * 64;
            if vr_sign, vert_rate = -vert_rate; end

        elseif metype == 19 && (mesub == 3 || mesub == 4)
            desc = 'Airborne Velocity (TAS)';
            if bitand(msg(6), uint8(4))
                hdg_raw = double(bitor(bitshift(uint16(bitand(msg(6), uint8(3))), 5), ...
                                       bitshift(uint16(msg(7)), -3)));
                heading = hdg_raw * 360 / 128;
            end

        else
            desc = sprintf('DF17 metype=%d sub=%d', metype, double(mesub));
        end

    elseif df == 11
        desc = 'All Call Reply';

    elseif df == 4 || df == 20
        desc = sprintf('Altitude Reply (DF%d)', df);
        ac13 = double(bitor(bitor(...
            bitshift(uint16(bitand(msg(3), uint8(31))), 6), ...
            bitshift(uint16(bitand(msg(4), uint8(128))), -2)), ...
            bitor(bitshift(uint16(bitand(msg(4), uint8(32))), -1), ...
                  uint16(bitand(msg(4), uint8(15))))));
        if bitand(msg(4), uint8(16))
            altitude = ac13 * 25 - 1000;
        end

    elseif df == 5 || df == 21
        a_sq = bitor(bitor(bitshift(uint16(bitand(msg(4),uint8(128))),-5), ...
                           bitshift(uint16(bitand(msg(3),uint8(2))),0)), ...
                     bitshift(uint16(bitand(msg(3),uint8(8))),-3));
        b_sq = bitor(bitor(bitshift(uint16(bitand(msg(4),uint8(2))),1), ...
                           bitshift(uint16(bitand(msg(4),uint8(8))),-2)), ...
                     bitshift(uint16(bitand(msg(4),uint8(32))),-5));
        c_sq = bitor(bitor(bitshift(uint16(bitand(msg(3),uint8(1))),2), ...
                           bitshift(uint16(bitand(msg(3),uint8(4))),-1)), ...
                     bitshift(uint16(bitand(msg(3),uint8(16))),-4));
        d_sq = bitor(bitor(bitshift(uint16(bitand(msg(4),uint8(1))),2), ...
                           bitshift(uint16(bitand(msg(4),uint8(4))),-1)), ...
                     bitshift(uint16(bitand(msg(4),uint8(16))),-4));
        squawk = double(a_sq)*1000 + double(b_sq)*100 + double(c_sq)*10 + double(d_sq);
        desc   = sprintf('Identity Reply (DF%d) Squawk=%04d', df, squawk);

    else
        desc = sprintf('DF%d', df);
    end

    %% Store result
    res_icao(n_good)      = icao;
    res_df(n_good)        = df;
    res_metype(n_good)    = metype;
    res_time_us(n_good)   = k0 / Fs * 1e6;
    res_altitude(n_good)  = altitude;
    res_lat_raw(n_good)   = lat_raw;
    res_lon_raw(n_good)   = lon_raw;
    res_velocity(n_good)  = velocity;
    res_heading(n_good)   = heading;
    res_vert_rate(n_good) = vert_rate;
    res_squawk(n_good)    = squawk;
    res_flight{n_good}    = flight;
    res_desc{n_good}      = desc;
    res_raw_hex{n_good}   = hex_str;
    res_score(n_good)     = peak_scores(di);

    %% Print message
    fprintf('--------------------------------------------------\n');
    fprintf('  Msg #%-4d  Time: %.2f us  Sample: %d\n', n_good, res_time_us(n_good), k0);
    fprintf('  Raw Hex  : %s\n', hex_str);
    fprintf('  DF       : %d\n', df);
    fprintf('  ICAO     : %06X\n', icao);
    fprintf('  Type     : %s\n', desc);
    fprintf('  MF Score : %.3f\n', peak_scores(di));
    if ~isempty(flight)
        fprintf('  Flight   : %s\n', flight);
    end
    if ~isnan(altitude)
        fprintf('  Altitude : %d ft\n', round(altitude));
    end
    if ~isnan(lat_raw)
        fprintf('  CPR Lat  : %d   CPR Lon: %d\n', round(lat_raw), round(lon_raw));
    end
    if ~isnan(velocity)
        fprintf('  Speed    : %.1f kt   Heading: %.1f deg\n', velocity, heading);
    end
    if ~isnan(vert_rate)
        fprintf('  Vert Rate: %d fpm\n', round(vert_rate));
    end
    if ~isnan(squawk)
        fprintf('  Squawk   : %04d\n', round(squawk));
    end

end % message loop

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
    fprintf('  Pass rate           : %.1f%%\n', 100*n_good/length(peak_samples));
end

if n_good > 0
    unique_icao = unique(res_icao(1:n_good));
    fprintf('  Unique aircraft     : %d\n\n', length(unique_icao));
    fprintf('  Aircraft seen:\n');
    fprintf('  %-8s  %-8s  %s\n', 'ICAO', 'Flight', 'Messages');
    fprintf('  %-8s  %-8s  %s\n', '------', '------', '--------');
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
        fprintf('  %06X   %-8s  %d\n', ic, fname, nmsg);
    end
end
fprintf('=======================================================\n\n');

%% ----------------------------------------------------------
%  PLOT
%% ----------------------------------------------------------
t_ms = (0:N-1) / Fs * 1000;

figure('Name', 'ADS-B Decoder');
plot(t_ms, env, 'Color', [0.4 0.6 1.0], 'LineWidth', 0.5);
hold on;

if ~isempty(peak_samples)
    for i = 1:length(peak_samples)
        plot([peak_samples(i) peak_samples(i)]/Fs*1000, ...
             [0 max(env)], 'r--', 'LineWidth', 1.0);
    end
    plot(peak_samples/Fs*1000, env(peak_samples), ...
         'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
end

xlabel('Time (ms)');
ylabel('Envelope |IQ|');
title(sprintf('ADS-B: %d bursts, %d valid messages', ...
      length(peak_samples), n_good));
grid on;

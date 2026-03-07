%% =========================================================
%  ADS-B CRC DIAGNOSTIC — MATLAB 2015
%  Finds the first preamble, decodes bits, shows exactly
%  what is happening at every step so we can fix CRC = 0%
%
%  Set filename below and Run.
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
MSG_BITS      = 112;
CRC_POLY      = 16773129;   % 0xFFF409

fprintf('=======================================================\n');
fprintf('  ADS-B CRC DIAGNOSTIC\n');
fprintf('=======================================================\n\n');

%% ----------------------------------------------------------
%  PARSE FILE (same as decoder)
%% ----------------------------------------------------------
fid = fopen(filename, 'r');
raw_lines = textscan(fid, '%s', 'Delimiter', '\n', 'WhiteSpace', '');
fclose(fid);
raw_lines   = raw_lines{1};
total_lines = length(raw_lines);

raw_vals = zeros(total_lines, 1, 'uint32');
for k = 1:total_lines
    ln = strtrim(raw_lines{k});
    if ~isempty(ln)
        raw_vals(k) = uint32(hex2dec(ln));
    end
end
clear raw_lines;

n_full    = floor(total_lines / FRAME_LEN);
leftover  = total_lines - n_full * FRAME_LEN;
n_partial = max(0, leftover - HEADER_LEN);
n_total   = n_full * PAYLOAD_LEN + n_partial;

I_flat = zeros(n_total, 1, 'single');
Q_flat = zeros(n_total, 1, 'single');
iq_idx = 1; line_idx = 1;

for f = 1:n_full
    line_idx = line_idx + HEADER_LEN;
    for k = 1:PAYLOAD_LEN
        word  = raw_vals(line_idx);
        q_raw = double(bitshift(word,-16));
        i_raw = double(bitand(word,uint32(65535)));
        if q_raw>=32768, q_raw=q_raw-65536; end
        if i_raw>=32768, i_raw=i_raw-65536; end
        I_flat(iq_idx) = single(i_raw);
        Q_flat(iq_idx) = single(q_raw);
        iq_idx=iq_idx+1; line_idx=line_idx+1;
    end
end
N = iq_idx-1;
I_flat = I_flat(1:N) - mean(I_flat(1:N));
Q_flat = Q_flat(1:N) - mean(Q_flat(1:N));
env = sqrt(I_flat.^2 + Q_flat.^2);

%% ----------------------------------------------------------
%  FIND FIRST PREAMBLE
%% ----------------------------------------------------------
tmpl = zeros(1, PREAMBLE_SAMP);
pulses_us = [0.0 0.5; 1.0 1.5; 3.5 4.0; 4.5 5.0];
for p = 1:4
    i0 = max(1, floor(pulses_us(p,1)*1e-6*Fs)+1);
    i1 = min(PREAMBLE_SAMP, floor(pulses_us(p,2)*1e-6*Fs));
    if i0<=i1, tmpl(i0:i1)=1; end
end
tmpl_norm = norm(tmpl);

% Scan first 2M samples for first preamble above 0.4
fprintf('Scanning for first preamble...\n');
scan_end = min(N - PREAMBLE_SAMP - MSG_BITS*BIT_SAMP, 2000000);
k0 = -1;
best_sc = 0;
for k = 1:scan_end
    win = double(env(k:k+PREAMBLE_SAMP-1))';
    raw = sum(win .* tmpl);
    le  = sum(win.^2);
    sc  = raw / (sqrt(le)*tmpl_norm + 1e-10);
    if sc > 0.40 && sc > best_sc
        best_sc = sc;
        k0 = k;
        % Once we find something good, fine scan nearby
        if sc > 0.80
            fine_start = max(1, k-20);
            fine_end   = min(scan_end, k+20);
            for kf = fine_start:fine_end
                winf = double(env(kf:kf+PREAMBLE_SAMP-1))';
                rawf = sum(winf.*tmpl);
                lef  = sum(winf.^2);
                scf  = rawf/(sqrt(lef)*tmpl_norm+1e-10);
                if scf > best_sc
                    best_sc = scf;
                    k0 = kf;
                end
            end
            break;
        end
    end
end

if k0 < 0
    fprintf('No preamble found above 0.40. Check signal.\n');
    return;
end

fprintf('Best preamble: sample=%d  score=%.4f  time=%.2f us\n\n', ...
        k0, best_sc, k0/Fs*1e6);

%% ----------------------------------------------------------
%  SHOW ENVELOPE AROUND PREAMBLE
%% ----------------------------------------------------------
fprintf('--- Envelope at preamble (samples k0 to k0+48) ---\n');
fprintf('Expected HIGH at indices: ');
fprintf('%d ', find(tmpl));
fprintf('\n');
fprintf('Sample  RelIdx  Envelope  Template  Note\n');
for i = 1:PREAMBLE_SAMP
    ki = k0 + i - 1;
    note = '';
    if tmpl(i)==1, note='PULSE'; else note='gap'; end
    fprintf('  %6d  %3d     %8.1f   %d         %s\n', ...
            ki, i, double(env(ki)), tmpl(i), note);
end
fprintf('\n');

%% ----------------------------------------------------------
%  DECODE BITS — SHOW ALL 112 IN DETAIL
%% ----------------------------------------------------------
k_data = k0 + PREAMBLE_SAMP;
fprintf('--- Bit decode (data starts at sample %d) ---\n', k_data);
fprintf('BIT  k_first  k_second  first_h   second_h   decoded\n');

bits = zeros(1, MSG_BITS);
for b = 1:MSG_BITS
    kb = k_data + (b-1)*BIT_SAMP;
    if kb + BIT_SAMP - 1 > N, break; end
    fh = mean(double(env(kb        : kb+HALF_BIT-1)));
    sh = mean(double(env(kb+HALF_BIT : kb+BIT_SAMP-1)));
    if fh > sh
        bits(b) = 1;
    else
        bits(b) = 0;
    end
    if b <= 32   % show first 32 bits in detail
        fprintf('  %3d  %7d  %8d  %8.1f  %9.1f   %d\n', ...
                b, kb, kb+HALF_BIT, fh, sh, bits(b));
    end
end
fprintf('  ... (remaining bits decoded, showing bytes below)\n\n');

%% ----------------------------------------------------------
%  PACK INTO BYTES AND SHOW
%% ----------------------------------------------------------
msg = zeros(1,14);
for B = 1:14
    bv = 0;
    for b = 1:8
        bv = bv*2 + bits((B-1)*8+b);
    end
    msg(B) = bv;
end

fprintf('--- 14 decoded bytes ---\n');
fprintf('Byte:  ');
for B=1:14, fprintf('%5d', B); end
fprintf('\nDec:   ');
for B=1:14, fprintf('%5d', msg(B)); end
fprintf('\nHex:   ');
for B=1:14, fprintf('   %02X', msg(B)); end
fprintf('\nBin:   ');
for B=1:14, fprintf(' %s', dec2bin(msg(B),8)); end
fprintf('\n\n');

%% ----------------------------------------------------------
%  SHOW WHAT DF, ICAO, METYPE ARE
%% ----------------------------------------------------------
df     = floor(msg(1)/8);
icao   = msg(2)*65536 + msg(3)*256 + msg(4);
if df==17 || df==18 || df==16 || df==19 || df==20 || df==21
    msglen = 14;
else
    msglen = 7;
end

fprintf('--- Message interpretation ---\n');
fprintf('DF (msg[1]>>3)    : %d\n', df);
fprintf('CA (msg[1]&7)     : %d\n', mod(msg(1),8));
fprintf('ICAO              : %06X\n', icao);
fprintf('Message length    : %d bytes\n', msglen);
if df==17 || df==18
    metype = floor(msg(5)/8);
    mesub  = mod(msg(5),8);
    fprintf('ME type           : %d\n', metype);
    fprintf('ME sub            : %d\n', mesub);
end
fprintf('\n');

%% ----------------------------------------------------------
%  CRC COMPUTATION — STEP BY STEP
%% ----------------------------------------------------------
fprintf('--- CRC-24 computation ---\n');
fprintf('Computing over bytes 1 to %d (excluding last 3 = CRC field)\n\n', msglen-3);

crc_val = 0;
for i = 1:(msglen-3)
    crc_val = bitxor(crc_val, msg(i)*65536);
    for j = 1:8
        if crc_val >= 8388608
            crc_val = bitxor(crc_val*2, CRC_POLY);
        else
            crc_val = crc_val*2;
        end
        crc_val = bitand(crc_val, 16777215);
    end
end

crc_computed = crc_val;
crc_received = msg(msglen-2)*65536 + msg(msglen-1)*256 + msg(msglen);

fprintf('CRC computed      : %06X  (%d)\n', crc_computed, crc_computed);
fprintf('CRC received      : %06X  (%d)\n', crc_received, crc_received);
fprintf('Match             : %s\n\n', mat2str(crc_computed == crc_received));

if crc_computed ~= crc_received
    fprintf('CRC MISMATCH — investigating causes:\n\n');

    %% TEST 1: Try inverted bits
    bits_inv = 1 - bits;
    msg_inv  = zeros(1,14);
    for B=1:14
        bv=0;
        for b=1:8, bv=bv*2+bits_inv((B-1)*8+b); end
        msg_inv(B)=bv;
    end
    crc_i=0;
    for i=1:msglen-3
        crc_i = bitxor(crc_i, msg_inv(i)*65536);
        for j=1:8
            if crc_i>=8388608, crc_i=bitxor(crc_i*2,CRC_POLY);
            else, crc_i=crc_i*2; end
            crc_i=bitand(crc_i,16777215);
        end
    end
    crc_rx_i = msg_inv(msglen-2)*65536+msg_inv(msglen-1)*256+msg_inv(msglen);
    fprintf('Test 1 — Inverted bits: CRC=%06X  RX=%06X  Match=%s\n', ...
            crc_i, crc_rx_i, mat2str(crc_i==crc_rx_i));

    %% TEST 2: Try reversed bit order per byte
    bits_rev = zeros(1,MSG_BITS);
    for B=1:14
        for b=1:8
            bits_rev((B-1)*8+b) = bits((B-1)*8+(9-b));
        end
    end
    msg_rev=zeros(1,14);
    for B=1:14
        bv=0;
        for b=1:8, bv=bv*2+bits_rev((B-1)*8+b); end
        msg_rev(B)=bv;
    end
    crc_r=0;
    for i=1:msglen-3
        crc_r=bitxor(crc_r,msg_rev(i)*65536);
        for j=1:8
            if crc_r>=8388608, crc_r=bitxor(crc_r*2,CRC_POLY);
            else, crc_r=crc_r*2; end
            crc_r=bitand(crc_r,16777215);
        end
    end
    crc_rx_r=msg_rev(msglen-2)*65536+msg_rev(msglen-1)*256+msg_rev(msglen);
    fprintf('Test 2 — Reversed bits/byte: CRC=%06X  RX=%06X  Match=%s\n', ...
            crc_r, crc_rx_r, mat2str(crc_r==crc_rx_r));

    %% TEST 3: Shift preamble by +1 sample
    k0b = k0 + 1;
    k_datab = k0b + PREAMBLE_SAMP;
    bits_p1 = zeros(1,MSG_BITS);
    for b=1:MSG_BITS
        kb=k_datab+(b-1)*BIT_SAMP;
        if kb+BIT_SAMP-1>N, break; end
        fh=mean(double(env(kb:kb+HALF_BIT-1)));
        sh=mean(double(env(kb+HALF_BIT:kb+BIT_SAMP-1)));
        if fh>sh, bits_p1(b)=1; end
    end
    msg_p1=zeros(1,14);
    for B=1:14
        bv=0;
        for b=1:8, bv=bv*2+bits_p1((B-1)*8+b); end
        msg_p1(B)=bv;
    end
    crc_p1=0;
    for i=1:msglen-3
        crc_p1=bitxor(crc_p1,msg_p1(i)*65536);
        for j=1:8
            if crc_p1>=8388608, crc_p1=bitxor(crc_p1*2,CRC_POLY);
            else, crc_p1=crc_p1*2; end
            crc_p1=bitand(crc_p1,16777215);
        end
    end
    crc_rx_p1=msg_p1(msglen-2)*65536+msg_p1(msglen-1)*256+msg_p1(msglen);
    fprintf('Test 3 — k_peak+1:  CRC=%06X  RX=%06X  Match=%s\n', ...
            crc_p1, crc_rx_p1, mat2str(crc_p1==crc_rx_p1));

    %% TEST 4: Shift preamble by -1 sample
    k0c = k0 - 1;
    if k0c >= 1
        k_datac = k0c + PREAMBLE_SAMP;
        bits_m1 = zeros(1,MSG_BITS);
        for b=1:MSG_BITS
            kb=k_datac+(b-1)*BIT_SAMP;
            if kb+BIT_SAMP-1>N, break; end
            fh=mean(double(env(kb:kb+HALF_BIT-1)));
            sh=mean(double(env(kb+HALF_BIT:kb+BIT_SAMP-1)));
            if fh>sh, bits_m1(b)=1; end
        end
        msg_m1=zeros(1,14);
        for B=1:14
            bv=0;
            for b=1:8, bv=bv*2+bits_m1((B-1)*8+b); end
            msg_m1(B)=bv;
        end
        crc_m1=0;
        for i=1:msglen-3
            crc_m1=bitxor(crc_m1,msg_m1(i)*65536);
            for j=1:8
                if crc_m1>=8388608, crc_m1=bitxor(crc_m1*2,CRC_POLY);
                else, crc_m1=crc_m1*2; end
                crc_m1=bitand(crc_m1,16777215);
            end
        end
        crc_rx_m1=msg_m1(msglen-2)*65536+msg_m1(msglen-1)*256+msg_m1(msglen);
        fprintf('Test 4 — k_peak-1:  CRC=%06X  RX=%06X  Match=%s\n', ...
                crc_m1, crc_rx_m1, mat2str(crc_m1==crc_rx_m1));
    end

    %% TEST 5: Try different BIT_SAMP values (in case Fs is slightly off)
    fprintf('\nTest 5 — Try different samples-per-bit:\n');
    for bsamp = 5:8
        hsamp = floor(bsamp/2);
        bits_t=zeros(1,MSG_BITS);
        kd = k0 + PREAMBLE_SAMP;
        for b=1:MSG_BITS
            kb=kd+(b-1)*bsamp;
            if kb+bsamp-1>N, break; end
            fh=mean(double(env(kb:kb+hsamp-1)));
            sh=mean(double(env(kb+hsamp:kb+bsamp-1)));
            if fh>sh, bits_t(b)=1; end
        end
        msg_t=zeros(1,14);
        for B=1:14
            bv=0;
            for b=1:8, bv=bv*2+bits_t((B-1)*8+b); end
            msg_t(B)=bv;
        end
        crc_t=0;
        for i=1:msglen-3
            crc_t=bitxor(crc_t,msg_t(i)*65536);
            for j=1:8
                if crc_t>=8388608, crc_t=bitxor(crc_t*2,CRC_POLY);
                else, crc_t=crc_t*2; end
                crc_t=bitand(crc_t,16777215);
            end
        end
        crc_rx_t=msg_t(msglen-2)*65536+msg_t(msglen-1)*256+msg_t(msglen);
        fprintf('  BIT_SAMP=%d (half=%d): CRC=%06X RX=%06X Match=%s  Hex: ', ...
                bsamp, hsamp, crc_t, crc_rx_t, mat2str(crc_t==crc_rx_t));
        for B=1:7, fprintf('%02X',msg_t(B)); end
        fprintf('\n');
    end

    %% TEST 6: Compare against known good ADS-B decoder output
    fprintf('\nTest 6 — First 7 bytes hex (should look like valid ADS-B):\n');
    fprintf('  Your decode : ');
    for B=1:7, fprintf('%02X',msg(B)); end
    fprintf('\n');
    fprintf('  DF=%d  ICAO=%06X\n', df, icao);
    fprintf('  DF17 = ADS-B (most common)\n');
    fprintf('  DF11 = All-call\n');
    fprintf('  If DF is not 0,4,5,11,17,18,20,21 — bits are likely wrong\n\n');

    %% TEST 7: Show envelope SNR at bit positions
    fprintf('Test 7 — Envelope SNR at first 8 data bit positions:\n');
    fprintf('  Bit  first_half  second_half  ratio   decoded\n');
    for b=1:8
        kb=k_data+(b-1)*BIT_SAMP;
        fh=mean(double(env(kb:kb+HALF_BIT-1)));
        sh=mean(double(env(kb+HALF_BIT:kb+BIT_SAMP-1)));
        rat=0;
        if sh>0, rat=fh/sh; end
        fprintf('  %3d  %9.1f  %11.1f  %6.2f   %d\n', ...
                b, fh, sh, rat, bits(b));
    end
    fprintf('\n');
    fprintf('  If ratio is close to 1.0 for all bits — very low SNR signal\n');
    fprintf('  If ratio is >3 or <0.33 — clean bit decisions\n\n');

else
    fprintf('CRC MATCHES! The decoder should work.\n');
    fprintf('Check that the decoder is using the same preamble location.\n');
end

%% ----------------------------------------------------------
%  PLOT: envelope zoom around this burst
%% ----------------------------------------------------------
k_start = max(1, k0 - 20);
k_stop  = min(N, k0 + PREAMBLE_SAMP + MSG_BITS*BIT_SAMP + 20);
t_zoom  = (k_start:k_stop) / Fs * 1e6;

figure('Name','CRC Diagnostic — Burst Zoom','Position',[100 100 1200 400]);
plot(t_zoom, double(env(k_start:k_stop)), 'b', 'LineWidth', 1.2);
hold on;
plot([k0 k0]/Fs*1e6, [0 max(double(env(k_start:k_stop)))], ...
     'r-', 'LineWidth', 2.0);
plot([(k0+PREAMBLE_SAMP) (k0+PREAMBLE_SAMP)]/Fs*1e6, ...
     [0 max(double(env(k_start:k_stop)))], 'g-', 'LineWidth', 1.5);
plot([(k0+PREAMBLE_SAMP+MSG_SAMP) (k0+PREAMBLE_SAMP+MSG_SAMP)]/Fs*1e6, ...
     [0 max(double(env(k_start:k_stop)))], 'm-', 'LineWidth', 1.5);
xlabel('Time (us)'); ylabel('Envelope |IQ|');
title(sprintf('Burst at sample %d  |  DF=%d  ICAO=%06X  CRC=%s', ...
      k0, df, icao, mat2str(crc_computed==crc_received)));
legend('Envelope','Preamble start','Data start','Data end');
grid on;

fprintf('=======================================================\n');
fprintf('  Copy the full output above and share it.\n');
fprintf('  Key things: Test 1-5 results, DF value, ratio column\n');
fprintf('=======================================================\n');

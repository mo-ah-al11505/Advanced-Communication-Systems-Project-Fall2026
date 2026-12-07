set(0, 'DefaultFigureWindowStyle', 'docked'); clear; clc;
%% ======= Digital Communications Project ======
%  Part 4     : Block Coding (Hamming / BCH) over AWGN
%  Cases      : 1. BPSK  + (7,4)    Hamming
%               2. BPSK  + (15,11)  Hamming
%               3. 16QAM + (255,131) BCH, compared with QPSK + (255,131) BCH
%  Channel    : AWGN(0,No/2) (baseband equivalent), hard-decision decoding
%  Eb/No      : refers to energy per INFORMATION bit  ->  Ec = Eb * (k/n)
%  Requires   : Communications Toolbox (encode/decode, comm.BCHEncoder/Decoder)
%  =====================================================

%% ================ Variables Definition ===============
Eb       = 1;                 % normalized to 1
Eb_No_dB = 0 : 1 : 15;
Eb_No    = 10 .^ (Eb_No_dB / 10);

N_target = 1e6;               % approx. num. of information bits per case

%  Case table: {label, modulation, code, n, k, t (correctable errors)}
cases = { ...
    'BPSK  uncoded',          'BPSK',  'none',    1,   1,   0;
    'BPSK  + Hamming(7,4)',   'BPSK',  'hamming', 7,   4,   1;
    'BPSK  + Hamming(15,11)', 'BPSK',  'hamming', 15,  11,  1;
    'QPSK  uncoded',          'QPSK',  'none',    1,   1,   0;
    '16QAM uncoded',          '16QAM', 'none',    1,   1,   0;
    'QPSK  + BCH(255,131)',   'QPSK',  'bch',     255, 131, 18;
    '16QAM + BCH(255,131)',   '16QAM', 'bch',     255, 131, 18};
N_case = size(cases, 1);

BER      = zeros(N_case, length(Eb_No));   % simulated BER
BER_theo = zeros(N_case, length(Eb_No));   % theoretical (approx.) BER

%% ================= Simulation Loop ===================
for c = 1 : N_case
    mod_type  = cases{c, 2};
    code_type = cases{c, 3};
    n = cases{c, 4};   k = cases{c, 5};   t = cases{c, 6};

    Ec = Eb * k / n;                       % energy per coded bit

    %  Number of codewords: multiple of 4 so the coded bits always fill
    %  whole BPSK/QPSK/16QAM symbols (no zero padding needed)
    N_blk = 4 * ceil(N_target / (4*k));
    bits  = randi([0 1], N_blk*k, 1);      % information bits

    %% ==================== 1. Encoder =================
    coded = channel_encode(bits, code_type, n, k);

    %% ==================== 2. Mapper ==================
    S = mapper(coded, mod_type, Ec);

    for i1 = 1 : length(Eb_No)
        %% ================== 3. Channel ===============
        No = Eb / Eb_No(i1);

        W = sqrt(No/2) * randn(size(S));               % real noise (I)
        if ~strcmp(mod_type, 'BPSK')
            W = W + j * sqrt(No/2) * randn(size(S));   % imaginary noise (Q)
        end
        X = S + W;

        %% ================= 4. Demapper ===============
        coded_hat = double(demapper(X, mod_type, Ec));

        %% ================= 5. Decoder ================
        bits_hat = channel_decode(coded_hat, code_type, n, k);

        %% ============== 6. BER Calculation ===========
        BER(c, i1) = mean(bits ~= bits_hat);
    end

    %% =============== Theoretical BER =================
    %  p      : raw (channel) bit error probability, with Ec/No = (Eb/No)*(k/n)
    %  Coded  : bounded-distance hard decoding approximation
    %           Pb ~ (1/n) * sum_{m=t+1}^{n} m*C(n,m)*p^m*(1-p)^(n-m)
    p = raw_ber(mod_type, Eb_No * k / n);
    if t == 0
        BER_theo(c, :) = p;
    else
        BER_theo(c, :) = hard_decoding_ber(p, n, t);
    end

    fprintf('%s done\n', cases{c, 1});
end

%% ============== Questions (a), (b), (c) ==============
%  (a) Hamming(7,4): d_min = 3 (single-error correcting, t = floor((3-1)/2) = 1).
dmin = 3;
fprintf('\n(a) Minimum distance of Hamming(7,4) = %d\n', dmin);

%  (b),(c) With the SAME energy per information bit, each coded bit only has
%  Ec = Eb*k/n < Eb, so the raw channel BER gets worse (-2.4 dB for (7,4),
%  -1.3 dB for (15,11)). The code wins only when its correction power
%  compensates this loss, i.e. above the crossover Eb/No found below.
%  Asymptotic hard-decision gain = 10*log10(k*(t+1)/n): 0.58 dB for (7,4) and
%  1.66 dB for (15,11), so (15,11) is the better choice if time is not a concern.
for c = 2 : 3
    cross = find(BER(c, :) < BER(1, :), 1);
    if ~isempty(cross)
        fprintf('    %s beats uncoded BPSK from Eb/No = %d dB\n', cases{c,1}, Eb_No_dB(cross));
    else
        fprintf('    %s never beats uncoded BPSK in this range\n', cases{c,1});
    end
end

%% ======================= Plotting ====================
%  ----------------- BPSK with Hamming codes -----------
figure;
col = {'r', 'g', 'b'};
for c = 1 : 3
    semilogy(Eb_No_dB, BER(c, :),      [col{c} '-o'], 'LineWidth', 1); hold on;
    semilogy(Eb_No_dB, BER_theo(c, :), [col{c} '--'], 'LineWidth', 1); hold on;
end
grid on; xlabel('Eb/No (dB)'); ylabel('BER');
title ('BPSK with Hamming codes: BER vs Eb/No over AWGN channel');
legend('Uncoded (Simulated)',         'Uncoded (Theoretical)', ...
       'Hamming(7,4) (Simulated)',    'Hamming(7,4) (Approx.)', ...
       'Hamming(15,11) (Simulated)',  'Hamming(15,11) (Approx.)');
ylim([1e-6 1]);

%  ------------- 16QAM / QPSK with BCH(255,131) --------
figure;
sel = [4 5 6 7];
col = {'g', 'm', 'b', 'r'};
for q = 1 : length(sel)
    c = sel(q);
    semilogy(Eb_No_dB, BER(c, :),      [col{q} '-o'], 'LineWidth', 1); hold on;
    semilogy(Eb_No_dB, BER_theo(c, :), [col{q} '--'], 'LineWidth', 1); hold on;
end
grid on; xlabel('Eb/No (dB)'); ylabel('BER');
title ('16QAM and QPSK with BCH(255,131): BER vs Eb/No over AWGN channel');
legend('QPSK uncoded (Simulated)',  'QPSK uncoded (Theoretical)', ...
       '16QAM uncoded (Simulated)', '16QAM uncoded (Theoretical)', ...
       'QPSK+BCH (Simulated)',      'QPSK+BCH (Approx.)', ...
       '16QAM+BCH (Simulated)',     '16QAM+BCH (Approx.)');
ylim([1e-6 1]);
%  Note: points with zero errors (BER = 0) are not drawn on a log axis.

%% ===================== Local Functions ===============
%  (Local functions in scripts need MATLAB R2016b or later; otherwise
%   save each one as its own .m file.)

%  ---------------------- Encoder ----------------------
function coded = channel_encode(bits, code_type, n, k)
    switch code_type
        case 'none'
            coded = bits;
        case 'hamming'
            msg   = reshape(bits, k, []).';                % each row = 1 message
            code  = encode(msg, n, k, 'hamming/binary');   % each row = 1 codeword
            coded = reshape(code.', [], 1);
        case 'bch'
            enc   = comm.BCHEncoder(n, k);
            coded = enc(bits);
    end
end

%  ---------------------- Decoder ----------------------
function bits_hat = channel_decode(coded_hat, code_type, n, k)
    switch code_type
        case 'none'
            bits_hat = coded_hat;
        case 'hamming'
            code     = reshape(coded_hat, n, []).';
            msg_hat  = decode(code, n, k, 'hamming/binary');
            bits_hat = reshape(msg_hat.', [], 1);
        case 'bch'
            dec      = comm.BCHDecoder(n, k);
            bits_hat = dec(coded_hat);
    end
end

%  ----------------------- Mapper ----------------------
%  Same constellations as Part 1 (Ec = energy per coded bit)
function S = mapper(bits, mod_type, Ec)
    switch mod_type
        case 'BPSK'     % 1 -> +sqrt(Ec), 0 -> -sqrt(Ec)
            S = (2*bits - 1) * sqrt(Ec);
        case 'QPSK'     % Gray code: I from the 1st bit, Q from the 2nd bit
            B = reshape(bits, 2, []);
            S = ((2*B(1,:) - 1) + 1j*(2*B(2,:) - 1)).' * sqrt(Ec);
        case '16QAM'    % 4ASK per axis: 00:-3, 01:-1, 11:+1, 10:+3
            Eo = Ec / 2.5;
            B  = reshape(bits, 4, []);
            S  = ((2*B(1,:) - 1) .* (3 - 2*B(2,:)) + ...
                  1j * (2*B(3,:) - 1) .* (3 - 2*B(4,:))).' * sqrt(Eo);
    end
end

%  ---------------------- Demapper ---------------------
%  Hard decisions from the constellation boundaries
function bits_hat = demapper(X, mod_type, Ec)
    switch mod_type
        case 'BPSK'
            bits_hat = real(X) > 0;
        case 'QPSK'
            b = [real(X) > 0, imag(X) > 0].';
            bits_hat = b(:);
        case '16QAM'
            Eo = Ec / 2.5;
            XI = real(X);   XQ = imag(X);
            b  = [XI > 0, abs(XI) < 2*sqrt(Eo), ...
                  XQ > 0, abs(XQ) < 2*sqrt(Eo)].';
            bits_hat = b(:);
    end
end

%  ------------- Raw BER of the uncoded scheme ---------
%  EcNo is the energy per CODED bit over No (linear)
function p = raw_ber(mod_type, EcNo)
    switch mod_type
        case {'BPSK', 'QPSK'}
            p = 0.5 * erfc(sqrt(EcNo));
        case '16QAM'
            p = (3/8) * erfc(sqrt(EcNo / 2.5));
    end
end

%  ---- Approx. BER of a t-error-correcting block code ----
function Pb = hard_decoding_ber(p, n, t)
    Pb = zeros(size(p));
    for m = t+1 : n
        %  log domain avoids overflow of C(n,m) for n = 255
        logC = gammaln(n+1) - gammaln(m+1) - gammaln(n-m+1);
        Pb   = Pb + m * exp(logC + m*log(p) + (n-m)*log(1-p));
    end
    Pb = Pb / n;
end

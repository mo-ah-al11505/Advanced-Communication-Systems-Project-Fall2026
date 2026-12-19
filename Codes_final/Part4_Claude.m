set(0, 'DefaultFigureWindowStyle', 'docked'); clear; clc;
%% ======= Digital Communications Project ======
%  Part 4     : Block Coding (Hamming / BCH) over AWGN
%  Cases      : 1. BPSK  + (7,4)    Hamming
%               2. BPSK  + (15,11)  Hamming
%               3. 16QAM + (255,131) BCH, compared with QPSK + (255,131) BCH
%  Channel    : AWGN(0,No/2) (baseband equivalent), hard-decision decoding
%  Eb/No      : energy per INFORMATION bit  ->  Ec = Eb * k/n
%  =====================================================

%% ================ Variables Definition ===============
Eb      = 1;
EbNo_dB = 0 : 1 : 15;
EbNo    = 10 .^ (EbNo_dB / 10);
N_info  = 1e6;                  % approx. num. of information bits per case

%  name, modulation, code, n, k
cases = { ...
    'BPSK  uncoded',          'BPSK',  'none',    1,   1; ...
    'BPSK  + Hamming(7,4)',   'BPSK',  'hamming', 7,   4; ...
    'BPSK  + Hamming(15,11)', 'BPSK',  'hamming', 15,  11; ...
    'QPSK  uncoded',          'QPSK',  'none',    1,   1; ...
    '16QAM uncoded',          '16QAM', 'none',    1,   1; ...
    'QPSK  + BCH(255,131)',   'QPSK',  'bch',     255, 131; ...
    '16QAM + BCH(255,131)',   '16QAM', 'bch',     255, 131};

BER = zeros(size(cases, 1), length(EbNo));

%% ================= Simulation Loop ===================
for c = 1 : size(cases, 1)
    [name, modu, code, n, k] = cases{c, :};

    Ec = Eb * k / n;                          % energy per CODED bit

    %  Number of codewords is a multiple of 4, so the coded bits always
    %  fill whole BPSK / QPSK / 16QAM symbols (no zero padding needed)
    N_cw = 4 * ceil(N_info / (4*k));
    bits = randi([0 1], N_cw * k, 1);

    coded = channel_encode(bits, code, n, k);         % 1. Encoder
    S     = mapper(coded, modu, Ec);                  % 2. Mapper

    for s = 1 : length(EbNo)
        No = Eb / EbNo(s);                            % 3. Channel
        W  = sqrt(No/2) * randn(size(S));
        if ~isreal(S)
            W = W + 1j * sqrt(No/2) * randn(size(S));
        end

        coded_hat = demapper(S + W, modu, Ec);        % 4. Demapper
        bits_hat  = channel_decode(double(coded_hat), code, n, k);   % 5. Decoder

        BER(c, s) = mean(bits ~= bits_hat);           % 6. BER
    end
    fprintf('%s done\n', name);
end

%% ================= Theoretical BER (uncoded) =========
BER_theo_BPSK  = 0.5 * erfc(sqrt(EbNo));              % BPSK and Gray QPSK
BER_theo_16QAM = (3/8) * erfc(sqrt(EbNo / 2.5));

%% ============== Questions (a), (b), (c) ==============
%  (a) Hamming codes have d_min = 3, so they correct t = 1 error per codeword.
fprintf('\n(a) Minimum distance of the Hamming codes = 3\n');

%  (b), (c) With the SAME energy per information bit, every coded bit has
%  only Ec = Eb*k/n  (-2.4 dB for (7,4), -1.3 dB for (15,11)), so the raw bit
%  errors increase. The code only wins above a crossover Eb/No, where its
%  correction power compensates this loss.
for c = 2 : 3
    cross = find(BER(c, :) < BER(1, :), 1);
    if ~isempty(cross)
        fprintf('    %s beats uncoded BPSK from Eb/No = %d dB\n', cases{c,1}, EbNo_dB(cross));
    else
        fprintf('    %s never beats uncoded BPSK in this range\n', cases{c,1});
    end
end

%% ======================= Plotting ====================
%  ----------------- BPSK with Hamming codes -----------
figure;
semilogy(EbNo_dB, BER(1,:),     'r-o', 'LineWidth', 1); hold on;
semilogy(EbNo_dB, BER(2,:),     'g-o', 'LineWidth', 1);
semilogy(EbNo_dB, BER(3,:),     'b-o', 'LineWidth', 1);
semilogy(EbNo_dB, BER_theo_BPSK, 'k--', 'LineWidth', 1);
grid on; xlabel('Eb/No (dB)'); ylabel('BER');
title('BPSK with Hamming codes: BER vs Eb/No over AWGN channel');
legend('Uncoded', 'Hamming(7,4)', 'Hamming(15,11)', 'Uncoded (Theory)');
ylim([1e-6 1]);

%  ------------- 16QAM / QPSK with BCH(255,131) --------
figure;
semilogy(EbNo_dB, BER(4,:),      'g-o', 'LineWidth', 1); hold on;
semilogy(EbNo_dB, BER(5,:),      'm-o', 'LineWidth', 1);
semilogy(EbNo_dB, BER(6,:),      'b-o', 'LineWidth', 1);
semilogy(EbNo_dB, BER(7,:),      'r-o', 'LineWidth', 1);
semilogy(EbNo_dB, BER_theo_BPSK,  'g--', 'LineWidth', 1);
semilogy(EbNo_dB, BER_theo_16QAM, 'm--', 'LineWidth', 1);
grid on; xlabel('Eb/No (dB)'); ylabel('BER');
title('16QAM and QPSK with BCH(255,131): BER vs Eb/No over AWGN channel');
legend('QPSK uncoded', '16QAM uncoded', 'QPSK + BCH', '16QAM + BCH', ...
       'QPSK uncoded (Theory)', '16QAM uncoded (Theory)');
ylim([1e-6 1]);
%  Note: points with zero errors (BER = 0) are not drawn on a log axis.

%% ===================== Local Functions ===============

%  ---------------------- Encoder ----------------------
function coded = channel_encode(bits, code, n, k)
    switch code
        case 'none'
            coded = bits;
        case 'hamming'
            msg   = reshape(bits, k, []).';                % each row = 1 message
            cw    = encode(msg, n, k, 'hamming/binary');   % each row = 1 codeword
            coded = reshape(cw.', [], 1);
        case 'bch'
            enc   = comm.BCHEncoder(n, k);
            coded = enc(bits);
    end
end

%  ---------------------- Decoder ----------------------
function bits_hat = channel_decode(coded_hat, code, n, k)
    switch code
        case 'none'
            bits_hat = coded_hat;
        case 'hamming'
            cw       = reshape(coded_hat, n, []).';
            msg_hat  = decode(cw, n, k, 'hamming/binary');
            bits_hat = reshape(msg_hat.', [], 1);
        case 'bch'
            dec      = comm.BCHDecoder(n, k);
            bits_hat = dec(coded_hat);
    end
end

%  ----------------------- Mapper ----------------------
%  Same constellations as Part 1. Ec = energy per coded bit.
function S = mapper(bits, modu, Ec)
    switch modu
        case 'BPSK'     % 0 -> -sqrt(Ec),  1 -> +sqrt(Ec)
            S = (2*bits - 1) * sqrt(Ec);
        case 'QPSK'     % Gray: b0 -> I, b1 -> Q
            B = reshape(bits, 2, []);
            S = reshape(((2*B(1,:) - 1) + 1j*(2*B(2,:) - 1)) * sqrt(Ec), size(bits, 1) / 2, []);
        case '16QAM'    % each axis is a 4ASK, Eo = Ec/2.5 (as in Part 1)
            a  = sqrt(Ec / 2.5);
            lv = [-3 -1 3 1];                 % 4ASK level of the bit pair 00, 01, 10, 11
            B  = reshape(bits, 4, []);
            I  = lv(2*B(1,:) + B(2,:) + 1);   % b0 b1 -> I
            Q  = lv(2*B(3,:) + B(4,:) + 1);   % b2 b3 -> Q
            S  = reshape((I + 1j*Q) * a, size(bits, 1) / 4, []);
    end
end

%  ---------------------- Demapper ---------------------
%  Hard decisions from the constellation boundaries.
function bits = demapper(X, modu, Ec)
    switch modu
        case 'BPSK'
            bits = real(X) > 0;
        case 'QPSK'
            b    = [real(X(:)).'; imag(X(:)).'] > 0;      % 2 x num. of symbols
            bits = reshape(b, size(X, 1) * 2, []);
        case '16QAM'    % boundaries per axis: 0 and +-2*sqrt(Eo)
            a = sqrt(Ec / 2.5);
            I = real(X(:)).';   Q = imag(X(:)).';
            b = [I > 0; abs(I) < 2*a; Q > 0; abs(Q) < 2*a];
            bits = reshape(b, size(X, 1) * 4, []);
    end
end

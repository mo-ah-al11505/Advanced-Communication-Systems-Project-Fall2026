set(0, 'DefaultFigureWindowStyle', 'docked'); clear; clc;
%% ======= Digital Communications Project ======
%  Part 3     : OFDM System Simulation
%  Chain      : Coding -> Interleaver -> Mapper -> 256-IFFT
%               -> Cyclic Extension -> Channel -> Receiver
%  Modulation : BPSK and 16QAM (same mappers as Part 1)
%  Coding     : No coding / Rate 1/5 repetition code
%  Channel    : (a) Rayleigh flat fading
%               (b) Frequency selective: every sub-carrier has its own
%                   independent Rayleigh fading (frequency domain)
%  =====================================================

%% ================ Variables Definition ===============
EbNo_dB = 0 : 2 : 30;
EbNo    = 10 .^ (EbNo_dB / 10);

N_ofdm  = 2000;   % OFDM symbols per batch
N_batch = 5;      % batches per SNR point (more batches = smoother curves)

mods     = {'BPSK', '16QAM'};
BER      = zeros(2, 2, 2, length(EbNo));   % BER(modulation, coding, channel, SNR)
%          modulation: 1 BPSK  | 2 16QAM
%          coding    : 1 none  | 2 repetition
%          channel   : 1 flat  | 2 frequency selective

%% ================= Simulation Loops ==================
for m = 1 : 2
    for c = 1 : 2
        for ch = 1 : 2
            for s = 1 : length(EbNo)
                for b = 1 : N_batch
                    ber = ofdm_ber(mods{m}, c == 2, ch == 1, EbNo(s), N_ofdm);
                    BER(m, c, ch, s) = BER(m, c, ch, s) + ber / N_batch;
                end
            end
        end
    end
    fprintf('%s done\n', mods{m});
end

%% ==================== Theoretical BER ================
%  Uncoded: every bit sees a Rayleigh fade with unit power, so the theory
%  is the same for both channels.
g = EbNo;

%  BPSK over Rayleigh
BER_theo_B = 0.5 * (1 - sqrt(g ./ (1 + g)));

%  16QAM over Rayleigh (Gray): Qr(k) = E[ Q( sqrt(k * Eb/No * |h|^2) ) ]
Qr          = @(k) 0.5 * (1 - sqrt(k * g ./ (2 + k * g)));
BER_theo_16 = (3*Qr(0.8) + 2*Qr(7.2) - Qr(20)) / 4;

%  BPSK + repetition over the frequency selective channel (ideal interleaving):
%  each coded bit fades independently with Ec/No = (Eb/No)/5, and the
%  majority vote fails when 3 or more of the 5 copies are wrong.
p              = 0.5 * (1 - sqrt((g/5) ./ (1 + g/5)));
BER_theo_B_rep = 10*p.^3.*(1-p).^2 + 5*p.^4.*(1-p) + p.^5;

%% ======================= Plotting ====================
for m = 1 : 2
    figure;
    semilogy(EbNo_dB, squeeze(BER(m,1,1,:)), 'r-o',  'LineWidth', 1); hold on;
    semilogy(EbNo_dB, squeeze(BER(m,2,1,:)), 'r--s', 'LineWidth', 1);
    semilogy(EbNo_dB, squeeze(BER(m,1,2,:)), 'b-o',  'LineWidth', 1);
    semilogy(EbNo_dB, squeeze(BER(m,2,2,:)), 'b--s', 'LineWidth', 1);

    if m == 1
        semilogy(EbNo_dB, BER_theo_B,     'k:', 'LineWidth', 2);
        semilogy(EbNo_dB, BER_theo_B_rep, 'g:', 'LineWidth', 2);
        legend('Flat, no coding',            'Flat, repetition', ...
               'Freq. selective, no coding', 'Freq. selective, repetition', ...
               'No coding (Theory)', 'Freq. selective, repetition (Theory)');
    else
        semilogy(EbNo_dB, BER_theo_16,    'k:', 'LineWidth', 2);
        legend('Flat, no coding',            'Flat, repetition', ...
               'Freq. selective, no coding', 'Freq. selective, repetition', ...
               'No coding (Theory)');
    end

    grid on; xlabel('Eb/No (dB)'); ylabel('BER');
    title(['OFDM ' mods{m} ': BER vs Eb/No over Rayleigh fading']);
    ylim([1e-5 1]);
end

%% ===================== Local Functions ===============

%  ---------- One OFDM simulation (N_ofdm symbols) -----
%  Returns the BER of the information bits.
function ber = ofdm_ber(modu, use_rep, is_flat, EbNo, N_ofdm)
    N_fft = 256;   % IFFT size = number of sub-carriers
    N_cp  = 16;    % cyclic extension length
    rep   = 5;     % repetition factor
    Eb    = 1;     % energy per INFORMATION bit
    No    = Eb / EbNo;

    %  Interleaver size R x C (BPSK size is our choice, 16QAM is given)
    if strcmp(modu, 'BPSK')
        bps = 1;   R = 16;   C = 16;
    else
        bps = 4;   R = 32;   C = 32;
    end
    N_coded = N_fft * bps;   % bits at the input of the mapper per OFDM symbol

    %% 1. Coding  (each column is one OFDM symbol)
    if use_rep
        N_info = floor(N_coded / rep);                    % BPSK: 51, 16QAM: 204
        bits   = randi([0 1], N_info, N_ofdm);
        coded  = repelem(bits, rep, 1);                   % every bit repeated 5 times in a row
        coded  = [coded; zeros(N_coded - rep*N_info, N_ofdm)];   % zero padding
        Ec     = Eb / rep;                                % energy per CODED bit
    else
        N_info = N_coded;
        bits   = randi([0 1], N_info, N_ofdm);
        coded  = bits;
        Ec     = Eb;
    end

    %% 2. Interleaver: write row by row in an R x C matrix, read column by column
    perm  = reshape(reshape(1 : N_coded, C, R).', [], 1);
    inter = coded(perm, :);

    %% 3. Mapper
    S = mapper(inter, modu, Ec);                          % N_fft x N_ofdm symbols

    %% 4. IFFT + Cyclic extension
    x    = ifft(S) * sqrt(N_fft);                         % sqrt(N_fft) keeps the power
    x_cp = [x(end-N_cp+1 : end, :); x];                   % copy the last N_cp samples to the front

    %% 5. Channel (modeled in the frequency domain, H = hr + j*hi)
    if is_flat
        h = (randn(1, N_ofdm) + 1j*randn(1, N_ofdm)) / sqrt(2);
        H = repmat(h, N_fft, 1);                          % same fade on all sub-carriers
    else
        H = (randn(N_fft, N_ofdm) + 1j*randn(N_fft, N_ofdm)) / sqrt(2);   % one fade per sub-carrier
    end
    W = sqrt(No/2) * (randn(N_fft, N_ofdm) + 1j*randn(N_fft, N_ofdm));    % AWGN(0, No/2) per dimension

    %% 6. Receiver
    %  Remove the cyclic extension and go back to the frequency domain.
    %  Because of the cyclic extension the channel is just a multiplication by
    %  H on every sub-carrier. The normalized FFT is unitary, so adding the
    %  noise after it is statistically the same as adding it before it.
    Y     = fft(x_cp(N_cp+1 : end, :)) / sqrt(N_fft);
    Y     = H .* Y + W;
    X_hat = Y ./ H;                                       % one-tap equalizer (perfect channel knowledge)

    rx_inter = demapper(X_hat, modu, Ec);                 % hard decisions

    rx_coded = zeros(N_coded, N_ofdm);
    rx_coded(perm, :) = rx_inter;                         % de-interleaver

    if use_rep
        %  Majority vote: each column holds the 5 copies of one bit
        copies   = reshape(rx_coded(1 : rep*N_info, :), rep, []);
        bits_hat = reshape(sum(copies, 1) > rep/2, N_info, N_ofdm);
    else
        bits_hat = rx_coded;
    end

    %% 7. BER
    ber = mean(bits(:) ~= bits_hat(:));
end

%  ----------------------- Mapper ----------------------
%  Same constellations as Part 1. Ec = energy per coded bit.
function S = mapper(bits, modu, Ec)
    switch modu
        case 'BPSK'     % 0 -> -sqrt(Ec),  1 -> +sqrt(Ec)
            S = (2*bits - 1) * sqrt(Ec);
        case '16QAM'    % each axis is a 4ASK, Eo = Ec/2.5 (as in Part 1)
            a  = sqrt(Ec / 2.5);
            lv = [-3 -1 3 1];                 % 4ASK level of the bit pair 00, 01, 10, 11
            B  = reshape(bits, 4, []);        % each column = 1 symbol (b0 b1 b2 b3)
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
        case '16QAM'    % boundaries per axis: 0 and +-2*sqrt(Eo)
            a = sqrt(Ec / 2.5);
            I = real(X(:)).';   Q = imag(X(:)).';
            b = [I > 0; abs(I) < 2*a; Q > 0; abs(Q) < 2*a];     % 4 x num. of symbols
            bits = reshape(b, size(X, 1) * 4, []);
    end
end

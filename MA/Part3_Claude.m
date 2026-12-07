set(0, 'DefaultFigureWindowStyle', 'docked'); clear; clc;
%% ======= Digital Communications Project ======
%  Part 3     : OFDM System Simulation
%  Chain      : Coding -> Interleaver -> Mapper -> 256-IFFT
%               -> Cyclic Extension -> Channel -> Receiver
%  Modulation : BPSK and 16QAM (same mappers as Part 1)
%  Coding     : No coding / Rate 1/5 repetition code
%  Channel    : (a) Rayleigh flat fading
%               (b) Frequency selective (each sub-carrier has its own
%                   independent Rayleigh fading, modeled in frequency domain)
%  =====================================================

%% ================ Variables Definition ===============
Eb       = 1;                 % energy per INFORMATION bit (normalized to 1)
Eb_No_dB = 0 : 2 : 30;
Eb_No    = 10 .^ (Eb_No_dB / 10);

N_fft    = 256;               % IFFT size = number of sub-carriers
N_cp     = 16;                % cyclic extension length (samples)
N_ofdm   = 3000;              % num. of OFDM symbols per simulation point
rep      = 5;                 % repetition factor (rate 1/5)

mod_name = {'BPSK', '16QAM'};
bps      = [1, 4];            % bits per symbol
Ri       = [16, 32];          % interleaver rows    (BPSK size is our choice)
Ci       = [16, 32];          % interleaver columns (Ri*Ci = N_fft*bps)

%  BER(modulation, coding, channel, SNR)
%  modulation: 1 BPSK | 2 16QAM
%  coding    : 1 none | 2 repetition
%  channel   : 1 flat | 2 frequency selective
BER = zeros(2, 2, 2, length(Eb_No));

%% ================= Simulation Loops ==================
for m = 1 : 2
    Nb_cod = N_fft * bps(m);   % bits at the mapper input per OFDM symbol

    %  Block interleaver: write row-wise, read column-wise
    idx  = reshape(1 : Nb_cod, Ci(m), Ri(m)).';  % idx(r,c) = (r-1)*Ci + c
    perm = idx(:);                               % column-wise read order

    for c = 1 : 2
        %% ==================== 1. Coding ==================
        if c == 1
            R        = 1;                        % no coding
            Nb_info  = Nb_cod;
            Nb_pad   = 0;
        else
            R        = 1 / rep;                  % repetition code
            Nb_info  = floor(Nb_cod / rep);      % e.g. BPSK: 51 bits per symbol
            Nb_pad   = Nb_cod - rep * Nb_info;   % zeros to fill the symbol
        end
        Ec   = Eb * R;   % energy per CODED bit (Eb is per information bit)

        %  Each column is one OFDM symbol
        bits = randi([0 1], Nb_info, N_ofdm);

        if c == 1
            coded = bits;
        else
            %  Repeat every bit 'rep' times (consecutively) then pad with zeros
            coded = [repelem(bits, rep, 1); zeros(Nb_pad, N_ofdm)];
        end

        %% ================= 2. Interleaver ================
        %  Spreads the repeated bits over far-apart sub-carriers
        inter = coded(perm, :);

        %% =================== 3. Mapper ===================
        if m == 1
            %  BPSK: 1 -> +sqrt(Ec), 0 -> -sqrt(Ec)
            S = (2*inter - 1) * sqrt(Ec);
        else
            %  16QAM: 2 bits per 4ASK axis (00:-3, 01:-1, 11:+1, 10:+3)
            %  First bit gives the sign, second bit gives the magnitude
            Eo = Ec / 2.5;                       % same as Part 1 (Es = 4*Ec)
            B  = reshape(inter, 4, []);          % each column is 1 QAM symbol
            S_I = (2*B(1,:) - 1) .* (3 - 2*B(2,:)) * sqrt(Eo);
            S_Q = (2*B(3,:) - 1) .* (3 - 2*B(4,:)) * sqrt(Eo);
            S   = reshape(S_I + j * S_Q, N_fft, N_ofdm);
        end

        %% ============= 4. IFFT + Cyclic Extension ========
        %  sqrt(N_fft) keeps the energy (Parseval): sample power = symbol power
        x    = ifft(S, N_fft) * sqrt(N_fft);
        x_cp = [x(end-N_cp+1 : end, :); x];      % copy the last N_cp samples to the front

        for ch = 1 : 2
            for i1 = 1 : length(Eb_No)
                %% ================= 5. Channel ================
                No = Eb / Eb_No(i1);

                if ch == 1
                    %  Flat fading: one Rayleigh coefficient per OFDM symbol
                    H    = (randn(1, N_ofdm) + j * randn(1, N_ofdm)) / sqrt(2);
                    y_cp = x_cp .* H;
                else
                    %  Frequency selective: independent Rayleigh per sub-carrier,
                    %  applied in the frequency domain (then back to time domain)
                    H    = (randn(N_fft, N_ofdm) + j * randn(N_fft, N_ofdm)) / sqrt(2);
                    x_f  = fft(x_cp(N_cp+1 : end, :), N_fft) / sqrt(N_fft);
                    y_t  = ifft(H .* x_f, N_fft) * sqrt(N_fft);
                    y_cp = [y_t(end-N_cp+1 : end, :); y_t];
                end

                %  AWGN(0, No/2) per dimension
                W    = sqrt(No/2) * (randn(size(y_cp)) + j * randn(size(y_cp)));
                y_cp = y_cp + W;

                %% ================ 6. Receiver ================
                %  Remove cyclic extension and go back to frequency domain
                Y     = fft(y_cp(N_cp+1 : end, :), N_fft) / sqrt(N_fft);

                %  One-tap zero-forcing equalizer (perfect channel knowledge)
                X_hat = Y ./ H;

                %  ---------------- Demapper -----------------
                if m == 1
                    bits_hat_int = real(X_hat) > 0;
                else
                    %  Decision boundaries per axis: 0 and +-2*sqrt(Eo)
                    XI = real(X_hat(:));
                    XQ = imag(X_hat(:));
                    b  = [XI > 0, abs(XI) < 2*sqrt(Eo), ...
                          XQ > 0, abs(XQ) < 2*sqrt(Eo)].';   % 4 x (N_fft*N_ofdm)
                    bits_hat_int = reshape(b, Nb_cod, N_ofdm);
                end

                %  ------------- De-interleaver --------------
                bits_hat_cod = zeros(Nb_cod, N_ofdm);
                bits_hat_cod(perm, :) = bits_hat_int;

                %  ------------ Repetition decoder -----------
                %  Hard majority vote over each group of 'rep' bits
                if c == 1
                    bits_hat = bits_hat_cod;
                else
                    r        = reshape(bits_hat_cod(1 : rep*Nb_info, :), rep, Nb_info, N_ofdm);
                    bits_hat = reshape(sum(r, 1) >= (rep+1)/2, Nb_info, N_ofdm);
                end

                %% ============== 7. BER Calculation ===========
                BER(m, c, ch, i1) = mean(bits(:) ~= bits_hat(:));
            end
        end
    end
    fprintf('%s done\n', mod_name{m});
end

%% ==================== Theoretical BER ================
%  Uncoded OFDM: every bit sees Rayleigh fading with unit power, so the
%  theory is the same for both channels.
g = Eb_No;

%  BPSK over Rayleigh
BER_theo_B   = 0.5 * (1 - sqrt(g ./ (1 + g)));

%  16QAM over Rayleigh (Gray, 4ASK per axis). Qr(k) = E[Q(sqrt(k*Eb/No*|h|^2))]
Qr           = @(k) 0.5 * (1 - sqrt(k .* g ./ (2 + k .* g)));
BER_theo_16  = 0.25 * ((Qr(0.8) + Qr(7.2)) + (2*Qr(0.8) + Qr(7.2) - Qr(20)));

%  BPSK + repetition over frequency selective channel (ideal interleaving):
%  coded bits fade independently, each with Ec/No = Eb/No / rep,
%  and the majority vote fails when 3 or more of the 5 bits are wrong.
p            = 0.5 * (1 - sqrt((g/rep) ./ (1 + g/rep)));
BER_theo_B_rep = 10*p.^3.*(1-p).^2 + 5*p.^4.*(1-p) + p.^5;

%% ======================= Plotting ====================
for m = 1 : 2
    figure;

    semilogy(Eb_No_dB, squeeze(BER(m,1,1,:)), 'r-o',  'LineWidth', 1); hold on;
    semilogy(Eb_No_dB, squeeze(BER(m,2,1,:)), 'r--s', 'LineWidth', 1); hold on;
    semilogy(Eb_No_dB, squeeze(BER(m,1,2,:)), 'b-o',  'LineWidth', 1); hold on;
    semilogy(Eb_No_dB, squeeze(BER(m,2,2,:)), 'b--s', 'LineWidth', 1); hold on;

    if m == 1
        semilogy(Eb_No_dB, BER_theo_B,     'k:', 'LineWidth', 2); hold on;
        semilogy(Eb_No_dB, BER_theo_B_rep, 'g:', 'LineWidth', 2);
        legend('Flat, no coding (Sim)', 'Flat, repetition (Sim)', ...
               'Freq. selective, no coding (Sim)', 'Freq. selective, repetition (Sim)', ...
               'No coding (Theory)', 'Freq. selective, repetition (Theory)');
    else
        semilogy(Eb_No_dB, BER_theo_16,    'k:', 'LineWidth', 2);
        legend('Flat, no coding (Sim)', 'Flat, repetition (Sim)', ...
               'Freq. selective, no coding (Sim)', 'Freq. selective, repetition (Sim)', ...
               'No coding (Theory)');
    end

    grid on; xlabel('Eb/No (dB)'); ylabel('BER');
    title (['OFDM ' mod_name{m} ': BER vs Eb/No over Rayleigh fading']);
    ylim([1e-5 1]);
end

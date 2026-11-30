set(0, 'DefaultFigureWindowStyle', 'docked'); clear; clc;
%% ======= Advanced Communication Systems Project ======
%  Part 1     : Single Carrier Communication System
%  Modulation : BPSK, QPSK, 8PSK, 16QAM and BFSK
%  Channel    : AWGN(0,No/2) (baseband equivalent)
%  =====================================================

%% ================ Variables Definition ===============
Eb       = 1;   % normalized to 1
Eb_No_dB = 0 : 1 : 15;
Eb_No    = 10 .^ (Eb_No_dB / 10);

BER_B    = zeros(size(Eb_No));      % BER of BPSK
BER_Q1   = zeros(size(Eb_No));      % BER of QPSK (code 1)
BER_Q2   = zeros(size(Eb_No));      % BER of QPSK (code 2)
BER_8    = zeros(size(Eb_No));      % BER of 8PSK
BER_16   = zeros(size(Eb_No));      % BER of 16QAM
BER_F    = zeros(size(Eb_No));      % BER of BFSK

N_bits   = 1e6; % num. of bits (large enough for low BER)
bits     = randi([0 1], N_bits, 1); % bits generation

%  ------------------------- BFSK ----------------------
%  Time variables
Tb = 1;
dt = Tb/10;
t  = 0 : dt : Tb-dt;

%  Frequency variables
df = 1/Tb;

%  Basis signals (baseband)
phi1 = sqrt(2/Tb) * exp(j * (2*pi*df) * t);
phi2 = sqrt(2/Tb) * exp(j * (4*pi*df) * t);

%% ==================== 1. Mapper ======================
%  S represents the transmitted signal

%  -------------- BPSK: 1 bit  per symbol --------------
%  1 -> sqrt(Eb), 0 -> -sqrt(Eb)
S_B = (2*bits - 1) * sqrt(Eb);

%  -------------- QPSK: 2 bit  per symbol --------------
Eo_Q = 2*Eb; % from section slides: "Tutorial 04&05"

%  Zero padding
bits_Q = [bits; zeros(mod(-N_bits, 2), 1)];
Ns_Q   = length(bits_Q)/2; % num. of symbols

%  Code 1: Gray Code
%  Generate BPSK symbols
S_Q1_temp = (2*bits_Q - 1) * sqrt(Eo_Q/2);
%  Combine each 2 BPSK symbols into a QPSK symbol of I and Q components
S_Q1 = zeros(Ns_Q, 1);
for i1= 1 : 1 : length(S_Q1)
    S_Q1(i1) = S_Q1_temp(2*i1 - 1) + j * S_Q1_temp(2*i1);
end

%  Code 2: Non-Gray Code
S_Q2 = zeros(Ns_Q, 1);
for i1= 1 : 1 : length(S_Q2)
    temp = [bits_Q(2*i1- 1), bits_Q(2*i1)];
    if     temp == [0 0]
        S_Q2(i1) = sqrt(Eo_Q/2) * (-1-j);
    elseif temp == [0 1]
        S_Q2(i1) = sqrt(Eo_Q/2) * (-1+j);
    elseif temp == [1 1]
        S_Q2(i1) = sqrt(Eo_Q/2) * ( 1-j);
    elseif temp == [1 0]
        S_Q2(i1) = sqrt(Eo_Q/2) * ( 1+j);
    end
end

%  -------------- 8PSK:  3 bits per symbol -------------
Eo_8 = 3*Eb; % from section slides: "Tutorial 04&05"

%  Zero padding
bits_8 = [bits; zeros(mod(-N_bits, 3), 1)];
Ns_8   = length(bits_8)/3; % num. of symbols

S_8 = zeros(Ns_8, 1);
for i1= 1 : 1 : length(S_8)
    temp = [bits_8(3*i1- 2), bits_8(3*i1- 1), bits_8(3*i1)];
    if     temp == [0 0 0]
        S_8(i1) = sqrt(Eo_8);
    elseif temp == [0 0 1]
        S_8(i1) = sqrt(Eo_8/2) * (1+j);
    elseif temp == [0 1 1]
        S_8(i1) = sqrt(Eo_8) * j;
    elseif temp == [0 1 0]
        S_8(i1) = sqrt(Eo_8/2) * (-1+j);
    elseif temp == [1 1 0]
        S_8(i1) = -sqrt(Eo_8);
    elseif temp == [1 1 1]
        S_8(i1) = -sqrt(Eo_8/2) * (1+j);
    elseif temp == [1 0 1]
        S_8(i1) = -sqrt(Eo_8) * j;
    elseif temp == [1 0 0]
        S_8(i1) = sqrt(Eo_8/2) * (1-j);
    end
end

%  -------------- 16QAM: 4 bits per symbol -------------
Eo_16 = Eb/2.5; % from section slides: "tutorial 04&05"

%  Zero padding
bits_16 = [bits; zeros(mod(-N_bits, 4), 1)];
Ns_16   = length(bits_16)/4; % num. of symbols

%  Generate 4ASK symbols
S_16_temp = zeros(Ns_16*2, 1);
for i1= 1 : 1 : length(S_16_temp)
    temp = [bits_16(2*i1- 1), bits_16(2*i1)];
    if     temp == [0 0]
        S_16_temp(i1) = -3*sqrt(Eo_16);
    elseif temp == [0 1]
        S_16_temp(i1) = -1*sqrt(Eo_16);
    elseif temp == [1 1]
        S_16_temp(i1) =  1*sqrt(Eo_16);
    elseif temp == [1 0]
        S_16_temp(i1) =  3*sqrt(Eo_16);
    end
end

%  Combine each 2 4ASK symbols into a 16QAM symbol of I and Q
S_16 = zeros(Ns_16, 1);
for i1= 1 : 1 : length(S_16)
    S_16(i1) = S_16_temp(2*i1- 1) + j * S_16_temp(2*i1);
end

%  ------------------------- BFSK ----------------------
S_F = sqrt(Eb) * ((1-bits)*phi1 + (bits)*phi2);

for i1= 1 : 1 : length(Eb_No)
    %% ==================== 2. Channel =====================
    %  W represents the noise    signal
    %  X represents the recieved signal (output of the channel)
    
    No   = Eb / Eb_No(i1);
    
    %  ------------------------- BPSK ----------------------
    W    = sqrt(No/2) .* randn(N_bits, 1);
    X_B  = S_B + W;
    
    %  ------------------------- QPSK ----------------------
    W    = sqrt(No/2) .* (randn(Ns_Q,  1) + j * randn(Ns_Q,  1));
    X_Q1 = S_Q1 + W;
    X_Q2 = S_Q2 + W;
    
    %  ------------------------- 8PSK ----------------------
    W    = sqrt(No/2) .* (randn(Ns_8,  1) + j * randn(Ns_8,  1));
    X_8  = S_8 + W;

    %  ------------------------- 16QAM ---------------------
    W    = sqrt(No/2) .* (randn(Ns_16, 1) + j * randn(Ns_16, 1));
    X_16 = S_16 + W;

    %  ------------------------- BFSK ----------------------
    W    = sqrt(No/dt) .* (randn(N_bits, length(t)) + j * randn(N_bits, length(t)));
    %  AI modification: instead of No/2 -> No/dt, why?!!
    X_F  = S_F + W;

    %% ==================== 3. Demapper ====================
    %  bits_hat represents the bits estimation of the recieved signal
    
    %  ----------- BPSK: Decision boundary is 0 ------------
    %  From the constellation diagram

    bits_hat_B  = (X_B > 0);

    %  ----------- QPSK: Decision boundary is 0 ------------
    %  Code 1
    XI_Q1  = real(X_Q1); % the LSB (b0)
    XQ_Q1  = imag(X_Q1); % the MSB (b1)
    
    %  From the constellation diagram
    b0_hat = (XI_Q1 > 0);
    b1_hat = (XQ_Q1 > 0);

    bits_hat_Q1 = [b0_hat, b1_hat];
    %  Diminsions are (Ns_Q * 2)
    %  Each row represents 2 bits (1 symbol)

    bits_hat_Q1 = bits_hat_Q1';
    %  Diminsions are (2 * Ns_Q)
    %  Transpose the matrix to get each column represent 1 symbol

    bits_hat_Q1 = bits_hat_Q1(:);
    %  Diminsions are ((2*Ns_Q) * 1)
    %  Put columns sequentialy to get a vector of bits

    %  Code 2
    XI_Q2  = real(X_Q2); % the LSB (b0)
    XQ_Q2  = imag(X_Q2); % the MSB (b1)
    
    %  From the constellation diagram
    b0_hat = (XI_Q2 > 0);
    b1_hat = (XI_Q2 .* XQ_Q2 < 0);

    bits_hat_Q2 = [b0_hat, b1_hat]';

    bits_hat_Q2 = bits_hat_Q2(:);
    
    %  ------------------------- 8PSK ----------------------
    XI_8 = real(X_8);
    XQ_8 = imag(X_8);

    bits_hat_8 = zeros(Ns_8, 3);
    %  The dimensions are (Ns_8 * 3)
    %  Each row represents 3 bits (1 symbol)

    for i2 = 1 : 1 : Ns_8
        theta = atan(abs(XQ_8(i2) / XI_8(i2)));

        if     (XI_8(i2) >= 0) && (XQ_8(i2) >= 0) % 1st Quadrant
            if     theta < pi/8
                bits_hat_8(i2, :) = [0 0 0];
            elseif theta < 3*pi/8
                bits_hat_8(i2, :) = [0 0 1];
            else
                bits_hat_8(i2, :) = [0 1 1];
            end

        elseif (XI_8(i2) < 0)  && (XQ_8(i2) >= 0) % 2nd Quadrant
            if     theta < pi/8
                bits_hat_8(i2, :) = [1 1 0];
            elseif theta < 3*pi/8
                bits_hat_8(i2, :) = [0 1 0];
            else
                bits_hat_8(i2, :) = [0 1 1];
            end

        elseif (XI_8(i2) < 0)  && (XQ_8(i2) < 0) % 3rd Quadrant
            if     theta < pi/8
                bits_hat_8(i2, :) = [1 1 0];
            elseif theta < 3*pi/8
                bits_hat_8(i2, :) = [1 1 1];
            else
                bits_hat_8(i2, :) = [1 0 1];
            end

        elseif (XI_8(i2) >= 0) && (XQ_8(i2) < 0) % 4th Quadrant
            if     theta < pi/8
                bits_hat_8(i2, :) = [0 0 0];
            elseif theta < 3*pi/8
                bits_hat_8(i2, :) = [1 0 0];
            else
                bits_hat_8(i2, :) = [1 0 1];
            end
        end
    end

    bits_hat_8 = bits_hat_8';
    bits_hat_8 = bits_hat_8(:);

    %  -----------------------------------------------------
    %  16QAM: Decision boundaries per axis are 0 and ±2 * sqrt(Eo)
    %  -----------------------------------------------------
    %  Divide the 16QAM symbols into 2 4ASK symbols (each of 2 bits)
    XI_16  = real(X_16); % the 2 LSBs (b0, b1)
    XQ_16  = imag(X_16); % the 2 MSBs (b2, b3)

    %  From the constellation diagram
    b0_hat = (XI_16 > 0);                      % sign of I
    b1_hat = (abs(XI_16) < 2*sqrt(Eo_16));     % inner vs outer on I
    b2_hat = (XQ_16 > 0);                      % sign of Q
    b3_hat = (abs(XQ_16) < 2*sqrt(Eo_16));     % inner vs outer on Q
    %  Diminsions of each matrix are (Ns_16 * 1)
    %  Each row represents 1 bit of a symbol

    bits_hat_16 = [b0_hat, b1_hat, b2_hat, b3_hat]';
    %  Diminsions are (4 * Ns_16)
    %  Each column represents 4 bits (1 symbol)

    bits_hat_16 = bits_hat_16(:);

    %  ----------------------- BFSK  -----------------------
    X1_F = real(sum(X_F .* conj(phi1), 2) * dt);
    X2_F = real(sum(X_F .* conj(phi2), 2) * dt);
    % 2 is for summing over the 2nd diminsion (columns) which represents time
    
    bits_hat_F = (X1_F < X2_F);

    %% ================= 4. BER Calculation ================
    %  (bits ~= bits_hat) XOR, 1 -> error, 0 -> no error
    %  mean() = sum (num. of errors) / length (total bits) = BER

    %  ----------------------- BPSK  -----------------------
    BER_B(i1)   = mean(bits ~= bits_hat_B);

    %  ----------------------- QPSK  -----------------------
    BER_Q1(i1)  = mean(bits ~= bits_hat_Q1(1:N_bits));
    BER_Q2(i1)  = mean(bits ~= bits_hat_Q2(1:N_bits));

    %  ----------------------- 8PSK  -----------------------
    BER_8(i1)   = mean(bits ~= bits_hat_8 (1:N_bits));

    %  ----------------------- 16QAM -----------------------
    BER_16(i1)  = mean(bits ~= bits_hat_16(1:N_bits));

    %  ----------------------- BFSK  -----------------------
    BER_F(i1)   = mean(bits ~= bits_hat_F);

end

%% ==================== Theoretical BER ================
%  BER_theo represents the theritical BER
%  The rules are from section slides "Tutorial 04&05"

%  ------------------------- BPSK  ---------------------
BER_theo_B   = (1/2) * erfc(sqrt(Eb_No));

%  ------------------------- QPSK  ---------------------
BER_theo_Q1  = (1/2) * erfc(sqrt(Eb_No)); % Code 1
% For code 2, it is difficult to calculate theritical BER
BER_theo_Q2 = (3/2) * BER_theo_Q1 - (BER_theo_Q1).^2;

%  ------------------------- 8PSK  ---------------------
BER_theo_8   = (1/3) * erfc(sqrt(3*Eb_No) * sin(pi/8));

%  ------------------------- 16QAM ---------------------
BER_theo_16  = (3/8) * erfc(sqrt(Eb_No/2.5));

%  ------------------------- BFSK  ---------------------
BER_theo_F   = (1/2) * erfc(sqrt(Eb_No/2));

%% ========================== PSD ======================

% AI generated

%  Normalized Simulated PSD of BFSK: S_B(f) / (2*Eb)
N_sym  = 100;                            % number of bits per realization
M      = min(2000, floor(N_bits/N_sym)); % number of realizations
N_samp = N_sym * length(t);              % samples per realization

%  Reshape S_F so each column is one continuous realization of N_sym bits
S_F_sub = S_F(1 : M*N_sym, :).';
S_F_mat = reshape(S_F_sub, N_samp, M);

%  FFT along time axis (dimension 1) and average power across realizations
S_F_fft   = fftshift(fft(S_F_mat, [], 1), 1);
PSD_sim_F = (mean(abs(S_F_fft).^2, 2) * (dt / N_samp)) / (2 * Eb);

%  Frequency axis
fs     = 1 / dt;
df_psd = fs / N_samp;
f      = (-N_samp/2 : N_samp/2 - 1)' * df_psd;

%  Normalized Theoretical PSD of Sunde's BFSK: S_B(f) / (2*Eb)
fc = 1.5 * df;
u  = (f - fc) * Tb;
PSD_theo_F = (4 * cos(pi * u).^2) ./ (pi^2 * (1 - 4 * u.^2).^2);

%  Handle 0/0 points at f1 = df and f2 = 2*df and add the two impulses (deltas)
idx_tones = abs(abs(u) - 0.5) < 1e-12;
PSD_theo_F(idx_tones) = (1/4) + (1 / (4 * Tb)) / df_psd;

%% ======================= Plotting ====================
figure;

%  ------------------------- BPSK  ---------------------
semilogy(Eb_No_dB, BER_B,       'r'  , 'LineWidth', 2); hold on;
semilogy(Eb_No_dB, BER_theo_B,  'r--', 'LineWidth', 2); hold on;

%  ------------------------- QPSK  ---------------------
semilogy(Eb_No_dB, BER_Q1,      'g'  , 'LineWidth', 1); hold on;
semilogy(Eb_No_dB, BER_theo_Q1, 'g--', 'LineWidth', 1); hold on;

%  ------------------------- 8PSK  ---------------------
semilogy(Eb_No_dB, BER_8,       'b'  , 'LineWidth', 1); hold on;
semilogy(Eb_No_dB, BER_theo_8,  'b--', 'LineWidth', 1); hold on;

%  ------------------------- 16QAM ---------------------
semilogy(Eb_No_dB, BER_16,      'm'  , 'LineWidth', 1); hold on;
semilogy(Eb_No_dB, BER_theo_16, 'm--', 'LineWidth', 1); hold on;

grid on; xlabel('Eb/No (dB)'); ylabel('BER');
title ('BER vs Eb/No over AWGN channel');
legend('BPSK  (Simulated)', 'BPSK  (Theoretical)', ...
       'QPSK  (Simulated)', 'QPSK  (Theoretical)', ...
       '8PSK  (Simulated)', '8PSK  (Theoretical)', ...
       '16QAM (Simulated)', '16QAM (Theoretical)');
ylim([1e-6 1]);

%  -------------------- QPSK comparison ----------------
figure;

%  ------------------------ Code 1 ---------------------
semilogy(Eb_No_dB, BER_Q1,      'g'  , 'LineWidth', 1); hold on;
semilogy(Eb_No_dB, BER_theo_Q1, 'g--', 'LineWidth', 1); hold on;

%  ------------------------ Code 2 ---------------------
semilogy(Eb_No_dB, BER_Q2,      'b', 'LineWidth', 1); hold on;
semilogy(Eb_No_dB, BER_theo_Q2, 'b--', 'LineWidth', 1); hold on;

grid on; xlabel('Eb/No (dB)'); ylabel('BER');
title ('QPSK: BER vs Eb/No over AWGN channel');
legend('Gray Code     (Simulated)', 'Gray Code     (Theoretical)', ...
       'Non-Gray Code (Simulated)', 'Non-Gray Code (Theoretical)');
ylim([1e-6 1]);

%  ------------------------- BFSK ----------------------

%  ------------------------- BER  ----------------------
figure;

semilogy(Eb_No_dB, BER_F,              'LineWidth', 1); hold on;
semilogy(Eb_No_dB, BER_theo_F,  'r--', 'LineWidth', 1); hold on;

grid on; xlabel('Eb/No (dB)'); ylabel('BER');
title ('BFSK: BER vs Eb/No over AWGN channel');
legend('Simulated', 'Theoretical');
ylim([1e-6 1]);

%  ------------------------- PSD  ----------------------
% AI generated
figure;

semilogy(f * Tb, PSD_sim_F,         'LineWidth', 1); hold on;
semilogy(f * Tb, PSD_theo_F, 'r--', 'LineWidth', 1);

grid on;
xlabel('Normalized Frequency (f \cdot T_b)');
ylabel('Normalized PSD (S_B(f) / 2E_b)');
title ('BFSK: Normalized Power Spectral Density (Baseband Equivalent)');
legend('Simulated PSD', 'Theoretical PSD');
xlim([-2 5]); ylim([1e-5 1e2]);
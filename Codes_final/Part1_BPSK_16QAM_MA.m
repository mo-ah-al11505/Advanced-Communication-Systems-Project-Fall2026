set(0, 'DefaultFigureWindowStyle', 'docked'); clear; clc;
%% ======= Advanced Communication Systems Project ======
%  Part 1     : Single Carrier Communication System
%  Modulation : BPSK and 16QAM
%  Channel    : AWGN(0,No/2) (baseband equivalent)
%  =====================================================

%% ================ Variables Definition ===============
Eb       = 1;          % normalized to 1
Eb_No_dB = 0 : 1 : 15; % Eb/No
Eb_No    = 10 .^ (Eb_No_dB / 10);

BER_B    = zeros(size(Eb_No));      % BER of BPSK
BER_16   = zeros(size(Eb_No));      % BER of 16QAM

N_bits   = 1e6;        % num. of bits (large enough for low BER)
bits     = randi([0 1], N_bits, 1); % bits generation

%% ==================== 1. Mapper ======================
%  S represents the transmitted signal

%  -------------- BPSK:  1 bit  per symbol -------------
% 1 -> sqrt(Eb), 0 -> -sqrt(Eb)
S_B = (2*bits - 1) * sqrt(Eb);

%  -------------- 16QAM: 4 bits per symbol -------------
Eo = Eb/2.5; % from sectioon slides: "tutorial 04&05" slide 28

%  Zero padding
bits_16 = [bits; zeros(mod(-N_bits,4), 1)];
Ns_16   = length(bits_16)/4; % num. of symbols

%  Generate 4ASK symbols
S_16_temp = zeros(Ns_16*2, 1);
for i = 1 : 1 : length(S_16_temp)
    temp = [bits_16(2*i - 1), bits_16(2*i)];
    if     temp == [0 0]
        S_16_temp(i) = -3 * sqrt(Eo);
    elseif temp == [0 1]
        S_16_temp(i) = -1 * sqrt(Eo);
    elseif temp == [1 1]
        S_16_temp(i) =  1 * sqrt(Eo);
    elseif temp == [1 0]
        S_16_temp(i) =  3 * sqrt(Eo);
    end
end

% Combine the each 2 4ASK symbols into 1 symbol of I and Q components
S_16 = zeros(Ns_16, 1);
for i = 1 : 1 : length(S_16)
    S_16(i) = S_16_temp(2*i - 1) + j * S_16_temp(2*i);
end

for i = 1 : 1 : length(Eb_No)
    %% ==================== 2. Channel =====================
    %  W represents the noise    signal
    %  X represents the recieved signal (output of the channel)
    
    No   = Eb / Eb_No(i);
    
    %  ------------------------- BPSK  ---------------------
    W    = sqrt(No/2) .* randn(N_bits, 1);
    X_B  = S_B + W;
    
    %  ------------------------- 16QAM ---------------------
    W    = sqrt(No/2) .* (randn(Ns_16, 1) + j * randn(Ns_16, 1));
    X_16 = S_16 + W;

    %% ==================== 3. Demapper ====================
    %  bits_hat represents the bits estimation of the recieved signal
    %  ----------- BPSK: Decision boundary is 0 ------------
    %  X > 0 -> decide 1, X < 0 -> decide 0
    bits_hat_B  = (X_B > 0);

    %  -----------------------------------------------------
    %  16QAM: Decision boundaries per axis are 0 and ±2 * sqrt(Eo)
    %  -----------------------------------------------------
    %  Divide the 16QAM symbols into 2 4ASK symbols (each of 2 bits)
    XI_16  = real(X_16); % the 2 LSBs (b0, b1)
    XQ_16  = imag(X_16); % the 2 MSBs (b2, b3)

    %  We can derive the following conditions for bits estimation ...
    %  from the constellation diagram
    b0_hat = (XI_16 > 0);                   % sign of I
    b1_hat = (abs(XI_16) < 2*sqrt(Eo));     % inner vs outer on I
    b2_hat = (XQ_16 > 0);                   % sign of Q
    b3_hat = (abs(XQ_16) < 2*sqrt(Eo));     % inner vs outer on Q
    %  The diminsions of each matrix are (Ns_16 * 1)
    %  Each row represents 1 bit of a symbol

    bits_hat_16 = [b0_hat, b1_hat, b2_hat, b3_hat];
    %  The diminsions are (Ns_16 * 4)
    %  Each row represents 4 bits (1 symbol)

    bits_hat_16 = bits_hat_16';
    %  The diminsions are (4 * Ns_16)
    %  Transpose the matrix to get each column...
    %  represents the 1 symbol

    bits_hat_16 = bits_hat_16(:);
    %  The diminsions are ((4*Ns_16) * 1)
    %  Put the columns one after another...
    %  to get a column matrix represents the bits
    
    %% ================= 4. BER Calculation ================
    %  (bits ~= bits_hat) acts as XOR, returning 1 for error...
    %  and 0 for no error
    %  mean() sums the 1s (num. of errors) and divides by...
    %  the vector length (total bits), which equals P(A) = n(A)/n(S)
    
    %  ----------------------- BPSK  -----------------------
    BER_B(i)  = mean(bits    ~= bits_hat_B );

    %  ----------------------- 16QAM -----------------------
    BER_16(i) = mean(bits ~= bits_hat_16(1:N_bits));

end

%% ==================== Theoretical BER ====================
%  BER_theo represents the theritical BER
%  The rules are from the section slides...
%  "Tutorial 04&05"

%  ------------------------- BPSK  -------------------------
BER_theo_B  = (1/2) * erfc(sqrt(Eb_No));

%  ------------------------- 16QAM -------------------------
BER_16_theo = (3/8) * erfc(sqrt(Eb_No/2.5));

%% ======================= Plotting ========================
figure;

%  ------------------------- BPSK  -------------------------
semilogy(Eb_No_dB, BER_B,       'b'  , 'LineWidth', 1); hold on;
semilogy(Eb_No_dB, BER_theo_B,  'b--', 'LineWidth', 1); hold on;

%  ------------------------- 16QAM -------------------------
semilogy(Eb_No_dB, BER_16,      'r'  , 'LineWidth', 1); hold on;
semilogy(Eb_No_dB, BER_16_theo, 'r--', 'LineWidth', 1); hold on;

grid on; xlabel('Eb/No (dB)'); ylabel('BER');
title ('BER vs Eb/No over AWGN channel');
legend('BPSK  (Simulated)', 'BPSK  (Theoretical)', ...
       '16QAM (Simulated)', '16QAM (Theoretical)');
ylim([1e-6 1]);
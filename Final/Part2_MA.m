set(0, 'DefaultFigureWindowStyle', 'docked'); clear; clc;
%% ======= Advanced Communication Systems Project ======
%  Part 2     : Rayleigh flat fading channel
%  Modulation : BPSK, QPSK, 16QAM
%  Channel    : Rayleigh flat fading channel + AWGN(0,No/2) 
%               (baseband equivalent)
%  =====================================================

%% ================ Variables Definition ===============
Eb       = 1;   % normalized to 1
Eb_No_dB = 0 : 1 : 15;
Eb_No    = 10 .^ (Eb_No_dB / 10);

BER_B    = zeros(size(Eb_No));      % BER of BPSK
BER_Q    = zeros(size(Eb_No));      % BER of QPSK (code 1)
BER_16   = zeros(size(Eb_No));      % BER of 16QAM

N_bits   = 1e6; % num. of bits (large enough for low BER)
bits     = randi([0 1], N_bits, 1); % bits generation

%% ==================== 1. Mapper ======================
%  S represents the transmitted signal

%  -------------- BPSK: 1 bit  per symbol --------------
%  1 -> sqrt(Eb), 0 -> -sqrt(Eb)
S_B = (2*bits - 1) * sqrt(Eb);

%  -------------- QPSK: 2 bit  per symbol --------------
%  Gray Code
Eo_Q = 2*Eb; % from section slides: "Tutorial 04&05"

%  Zero padding
bits_Q = [bits; zeros(mod(-N_bits, 2), 1)];
Ns_Q   = length(bits_Q)/2; % num. of symbols

%  Generate BPSK symbols
S_Q_temp = (2*bits_Q - 1) * sqrt(Eo_Q/2);
%  Combine each 2 BPSK symbols into a QPSK symbol of I and Q components
S_Q = zeros(Ns_Q, 1);
for i1= 1 : 1 : length(S_Q)
    S_Q(i1) = S_Q_temp(2*i1 - 1) + j * S_Q_temp(2*i1);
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


for i1= 1 : 1 : length(Eb_No)
    %% ==================== 2. Channel =====================
    %  h represents the channel impulse response
    %  W represents the noise    signal
    %  X represents the recieved signal (output of the channel)
    
    No   = Eb / Eb_No(i1);
    
    %  ------------------------- BPSK ----------------------
    %  h and the noise must be COMPLEX (hr + j*hi) even for BPSK.
    %  A real-only h is not Rayleigh and gives a wrong (much worse) BER.
    h_B  = sqrt(1/2)  .* (randn(N_bits, 1) + j * randn(N_bits, 1));
    W    = sqrt(No/2) .* (randn(N_bits, 1) + j * randn(N_bits, 1));
    X_B  = h_B .* S_B  + W;
    
    %  ------------------------- QPSK ----------------------
    h_Q  = sqrt(1/2)  .* (randn(Ns_Q,  1) + j * randn(Ns_Q,  1));
    W    = sqrt(No/2) .* (randn(Ns_Q,  1) + j * randn(Ns_Q,  1));
    X_Q  = h_Q .* S_Q  + W;

    %  ------------------------- 16QAM ---------------------
    h_16 = sqrt(1/2)  .* (randn(Ns_16, 1) + j * randn(Ns_16, 1));
    W    = sqrt(No/2) .* (randn(Ns_16, 1) + j * randn(Ns_16, 1));
    X_16 = h_16 .* S_16 + W;

    %% ==================== 3. Demapper ====================
    %  bits_hat represents the bits estimation of the recieved signal
    
    %  ----------- BPSK: Decision boundary is 0 ------------
    X_B = X_B ./ h_B;
    
    %  From the constellation diagram
    bits_hat_B  = (real(X_B) > 0);   % X_B is complex: decide on the real part

    %  ----------- QPSK: Decision boundary is 0 ------------
    X_Q = X_Q ./ h_Q;
    
    XI_Q  = real(X_Q); % the LSB (b0)
    XQ_Q  = imag(X_Q); % the MSB (b1)
    
    %  From the constellation diagram
    b0_hat = (XI_Q > 0);
    b1_hat = (XQ_Q > 0);

    bits_hat_Q = [b0_hat, b1_hat];
    %  Diminsions are (Ns_Q * 2)
    %  Each row represents 2 bits (1 symbol)

    bits_hat_Q = bits_hat_Q';
    %  Diminsions are (2 * Ns_Q)
    %  Transpose the matrix to get each column represent 1 symbol

    bits_hat_Q = bits_hat_Q(:);
    %  Diminsions are ((2*Ns_Q) * 1)
    %  Put columns sequentialy to get a vector of bits

    %  -----------------------------------------------------
    %  16QAM: Decision boundaries per axis are 0 and ±2 * sqrt(Eo)
    %  -----------------------------------------------------
    X_16 = X_16 ./ h_16;
    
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

    %% ================= 4. BER Calculation ================
    %  (bits ~= bits_hat) XOR, 1 -> error, 0 -> no error
    %  mean() = sum (num. of errors) / length (total bits) = BER

    %  ----------------------- BPSK  -----------------------
    BER_B(i1)   = mean(bits ~= bits_hat_B);

    %  ----------------------- QPSK  -----------------------
    BER_Q(i1)   = mean(bits ~= bits_hat_Q(1:N_bits));

    %  ----------------------- 16QAM -----------------------
    BER_16(i1)  = mean(bits ~= bits_hat_16(1:N_bits));

end

%% ==================== Theoretical BER ================
%  (Not required by the PDF, but it is a good sanity check)
g = Eb_No;
%  BPSK and Gray QPSK over Rayleigh fading (same BER)
BER_theo_B  = 0.5 * (1 - sqrt(g ./ (1 + g)));
%  16QAM over Rayleigh: Qr(k) = E[Q(sqrt(k * Eb/No * |h|^2))]
Qr          = @(k) 0.5 * (1 - sqrt(k * g ./ (2 + k * g)));
BER_theo_16 = (3*Qr(0.8) + 2*Qr(7.2) - Qr(20)) / 4;

%% ======================= Plotting ====================
figure;

semilogy(Eb_No_dB, BER_B,  'r', 'LineWidth', 1); hold on;
semilogy(Eb_No_dB, BER_Q,  'g', 'LineWidth', 1); hold on;
semilogy(Eb_No_dB, BER_16, 'b', 'LineWidth', 1); hold on;
semilogy(Eb_No_dB, BER_theo_B,  'k--', 'LineWidth', 1); hold on;
semilogy(Eb_No_dB, BER_theo_16, 'k:' , 'LineWidth', 1); hold on;

grid on; xlabel('Eb/No (dB)'); ylabel('BER');
title ('BER vs Eb/No over Rayleigh flat fading channel');
legend('BPSK', 'QPSK', '16QAM', 'BPSK/QPSK (Theory)', '16QAM (Theory)');
ylim([1e-6 1]);
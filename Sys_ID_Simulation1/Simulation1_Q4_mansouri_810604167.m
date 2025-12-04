clc 
clear 
close all

%% 
% Implementation for System Identification Course - Simulation 1, Task 4
%
% Author: [M.M.Mansouri] | Date: [2025-11-22] 
% Email: [mmhdimansouri@gmail.com]

%% 1- Parameters
%%
% Experiment specifications such as sampling time, duration, and other relevant parameters.
Experiment_specifications;

% Student number: 810604167 
a1 = 0.92;
a2 = -0.23;
a3 = 0.19;
b1 = 0.35;
b2 = 0.35;

% Override some of the parameters
sampling_num  = 2000;                 % Number of samples 
sampling_time = 0.02;                % Sampling time [seconds]
sampling_rate = 1 / sampling_time;   % Sampling frequency [Hz]
duration      = sampling_num / sampling_rate; % Duration of the signal [seconds]
noise_power   = 0.001; 
u_power = 1;
k = 0:sampling_num-1;      % sample index

%% 2- Generate input data u_i(t) and noise e(t)
%%

% 2-1- Generate the noise e(t)
white_noise;

% Load the noise, which is white Gaussian noise.
% To modify the code that generates this signal, refer to white_noise.m in the same directory.
load("data_white_noise.mat",'t','data_white_noise')

% Extract white-noise signal (used as e(t))
e_t = data_white_noise.u(:, 2);

% Plot e(t)
% figure
% plot(t, e_t,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
% ylabel ('white-noise signal e(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

% 2-2- Define the input signals u(t)

% Sine input
% u_t = sin(0.75 * k);
u_t = data_white_noise.u(:, 1);

% Plot input signals
figure
plot(t, u_t,'Linewidth',3);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('input signal u(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

%% 3- Simulate ARX system
%%
% To simulate the output, we use the simulate_ARX function, which maps the
% input u(t) and noise e(t) to the output y(t).

% 3-1- Output for sine input
y_t = simulate_ARX(u_t, e_t, a1, a2, a3, b1, b2);

% Plot Output for sine input
figure
plot(t, y_t,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
ylabel ('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

%% 4- True FRF of the System
%%
z = tf('z', sampling_time); % discrete-time variable z with sample time Ts

% True ARX transfer function:
Gz = (b1*z^-1 + b2*z^-2) / (1 - a1*z^-1 - a2*z^-2 - a3*z^-3);

% Normalized digital frequency [0, 2π] rad/sample:
w = linspace(0, pi, 300);   % rad/sample
w_d = w / sampling_time;    % rad/s
mag = zeros(length(w), 1);
[mag(:, 1), ~, w_out] = bode(Gz, w_d);

% Plot true FRF magnitude
figure
plot(w, 20 * log10(mag),'Linewidth',1.5);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('\omega (rad/sample)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel('Magnitude [dB]',       'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
title('True FRF magnitude |H(e^{j\omega})|')

%% 5- Finding Estimation Window (M)
%%
% 5-1- Create the impulse input
u_impulse_t = zeros(size(t));   % Initialize the input as zeros
u_impulse_t(1) =  1 / sampling_time;        % Set the impulse at t = 1 (unit impulse)

% 5-2- Simulate the impulse response
y_impulse_t = simulate_ARX(u_impulse_t, e_t, a1, a2, a3, b1, b2);

% Plot the impulse response
figure
plot(t, y_impulse_t, 'LineWidth', 2);
set(gca, 'FontSize', 20, 'FontName', 'Times New Roman')
xlabel ('t (s)', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')
ylabel ('Output y(t)', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')
title('Impulse Response of ARX System')

% 5-3- From the impulse response plot, we observe that the system output
% converges after approximately 100 steps. Therefore, we choose M = 100

% 5-3-1 if we use all samples as M
% M = sampling_num;
M1 = sampling_num;

% 5-3-2 if we use 5% of samples as M
M = 0.05 * sampling_num;
M2 = 0.05 * sampling_num;

% 5-3-3 if we use 15% of samples as M
M3 = 0.15 * sampling_num;

%% 6- Compute Cross-Correlation and Auto-Correlation for each inputs
%%

% The following steps compute the **Cross-Correlation** and **Auto-Correlation** 

% 6-1- Cross-Correlation and Auto-Correlation for sine input
[r_uu, lags] = xcorr(u_t, M, 'biased');
[r_yu, ~] = xcorr(y_t, u_t, M, 'biased');

% 6-2- Window in lag domain (cosine window on |τ| ≤ M)
tau = lags;  % lag index vector (same size as r_uu, r_yu)
w3_M = zeros(size(tau));
idx  = abs(tau) <= M;                       % where window is nonzero
w3_M(idx) = 0.5 * (1 + cos(pi * tau(idx) / M));

r_uu = r_uu .* w3_M;
r_yu = r_yu .* w3_M;

%% 7- Compute spectral densities Φ_u(ω) and Φ_yu(ω)
%%
% r_uu and r_yu must already be computed by xcorr (with lags in -(N-1):N-1)

% FFT of correlations → spectral densities
Phi_u  = fftshift(fft(r_uu));    % Φ_u(ω)
Phi_yu = fftshift(fft(r_yu));    % Φ_yu(ω)

omega = linspace(-pi, pi, length(r_uu)); 

% Plot |Φ_u(ω)|
figure
plot(omega, abs(Phi_u), 'LineWidth', 2);
set(gca, 'FontSize', 20, 'FontName', 'Times New Roman')
xlabel('\omega (rad/s)', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')
ylabel('|\Phi_u(\omega)|',    'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')
% title('Input spectrum |\Phi_u(\omega)|')

% Plot |Φ_yu(ω)|
figure
plot(omega, abs(Phi_yu), 'LineWidth', 2);
set(gca, 'FontSize', 20, 'FontName', 'Times New Roman')
xlabel('\omega (rad/s)', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')
ylabel('|\Phi_{yu}(\omega)|', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')
% title('Cross-spectrum |\Phi_{yu}(\omega)|')

%% 8- FRF estimate H(e^{j\omega}) and comparison with true FRF
%%

% FRF estimate from spectra: Ĥ(e^{j\omega}) = Φ_yu(ω) / Φ_u(ω) 
H_hat = Phi_yu ./ (Phi_u + 1e-12);  

% Only keep positive frequencies (0..pi)
idx = omega >= 0;
omega_pos = omega(idx);  
H_hat_pos = H_hat(idx);

% Plot magnitude of estimated FRF and true FRF
figure
plot(omega_pos, 20*log10(abs(H_hat_pos)), 'LineWidth', 2); hold on;
plot(w, 20*log10(mag), '--', 'LineWidth', 2);
grid on;
set(gca, 'FontSize', 20, 'FontName', 'Times New Roman')
xlabel('\omega (rad/s)', 'FontWeight','bold');
ylabel('Magnitude [dB]',       'FontWeight','bold');
legend('Estimated FRF','True FRF (bode)','Location','Best');
title('FRF magnitude: estimated vs. true')


%% 6- Compute Cross-Correlation and Auto-Correlation for each inputs
%%

% The following steps compute the **Cross-Correlation** and **Auto-Correlation** 

% 1
[r_uu1, lags1] = xcorr(u_t, M1, 'biased');
[r_yu1, ~] = xcorr(y_t, u_t, M1, 'biased');
Phi_u1  = fftshift(fft(r_uu1));    % Φ_u(ω)
Phi_yu1 = fftshift(fft(r_yu1));    % Φ_yu(ω)
omega1 = linspace(-pi, pi, length(r_uu1));
H_hat1 = Phi_yu1 ./ (Phi_u1 + 1e-12);  
idx11 = omega1 >= 0;
omega_pos1 = omega1(idx11);  
H_hat_pos1 = H_hat1(idx11);

% % 2
[r_uu2, lags2] = xcorr(u_t, M2, 'biased');
[r_yu2, ~] = xcorr(y_t, u_t, M2, 'biased'); 
tau2 = lags2;  % lag index vector (same size as r_uu, r_yu)
w3_M2 = zeros(size(tau2));
idx2  = abs(tau2) <= M2;                       % where window is nonzero
w3_M2(idx2) = 0.5 * (1 + cos(pi * tau2(idx2) / M2));
r_uu2 = r_uu2 .* w3_M2;
r_yu2 = r_yu2 .* w3_M2;
Phi_u2  = fftshift(fft(r_uu2));    % Φ_u(ω)
Phi_yu2 = fftshift(fft(r_yu2));    % Φ_yu(ω)
omega2 = linspace(-pi, pi, length(r_uu2)); 
H_hat2 = Phi_yu2 ./ (Phi_u2 + 1e-12);  
idx22 = omega2 >= 0;
omega_pos2 = omega2(idx22);  
H_hat_pos2 = H_hat2(idx22);

% 3
[r_uu3, lags3] = xcorr(u_t, M3, 'biased');
[r_yu3, ~] = xcorr(y_t, u_t, M3, 'biased');
tau3 = lags3;  % lag index vector (same size as r_uu, r_yu)
w3_M3 = zeros(size(tau3));
idx3  = abs(tau3) <= M3;                       % where window is nonzero
w3_M3(idx3) = 0.5 * (1 + cos(pi * tau3(idx3) / M3));
r_uu3 = r_uu3 .* w3_M3;
r_yu3 = r_yu3 .* w3_M3;
Phi_u3  = fftshift(fft(r_uu3));    % Φ_u(ω)
Phi_yu3 = fftshift(fft(r_yu3));    % Φ_yu(ω)
omega3 = linspace(-pi, pi, length(r_uu3)); 
H_hat3 = Phi_yu3 ./ (Phi_u3 + 1e-12);  
idx33 = omega3 >= 0;
omega_pos3 = omega3(idx33);  
H_hat_pos3 = H_hat3(idx33);

%  % Plot magnitude of estimated FRF and true FRF
figure
plot(omega_pos1, 20*log10(abs(H_hat_pos1)), 'LineWidth', 2); hold on;
plot(omega_pos2, 20*log10(abs(H_hat_pos2)), 'LineWidth', 2); hold on;
plot(omega_pos3, 20*log10(abs(H_hat_pos3)), 'LineWidth', 2); hold on;
plot(w, 20*log10(mag), '--', 'LineWidth', 2);
grid on;
set(gca, 'FontSize', 20, 'FontName', 'Times New Roman')
xlabel('\omega (rad/s)', 'FontWeight','bold');
ylabel('Magnitude [dB]',       'FontWeight','bold');
legend('Estimated FRF with M = sampling num','Estimated FRF with M = 5% sampling num', 'Estimated FRF with M = 15% sampling num', 'True FRF (bode)','Location','Best');
% title('FRF magnitude: estimated vs. true')
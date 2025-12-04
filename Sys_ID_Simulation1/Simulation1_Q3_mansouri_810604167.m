clc 
clear 
close all

%% 
% Implementation for System Identification Course - Simulation 1, Tas3
%
% Author: [M.M.Mansouri] | Date: [2025-11-20] 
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
sampling_num  = 10000;                 % Number of samples 
sampling_time = 0.01;                % Sampling time [seconds]
sampling_rate = 1 / sampling_time;   % Sampling frequency [Hz]
duration      = sampling_num / sampling_rate; % Duration of the signal [seconds]
noise_power   = 0.081; 
k = (0:sampling_num-1)';
Nss  = 4000;
k_ss = k(end-Nss+1:end);
Tseg = Nss;

%% Generate input data u_i(t) and noise e(t)
%%

% % 2-1- Generate the noise e(t)
white_noise;
 
% Load the noise, which is white Gaussian noise.
% To modify the code that generates this signal, refer to white_noise.m in the same directory.
load("data_white_noise.mat",'t','data_white_noise')

% Extract white-noise signal (used as e(t))
e_t = data_white_noise.u(:, 2);

% Zero noise
% e_t = zeros(size(k));

% Plot e(t)
% figure
% plot(t, e_t,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
% ylabel ('white-noise signal e(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

%% 2- True FRF of the system
%%
% Define the discrete-time transfer function of the ARX model and compute
% its true frequency response H(e^{j\omega}) on a grid of digital
% frequencies ω_d.

z = tf('z', sampling_time);   % Discrete-time variable z with sample time Ts

% True ARX transfer function G(z)
Gz = (b1*z^-1 + b2*z^-2) / (1 - a1*z^-1 - a2*z^-2 - a3*z^-3);

% Digital frequency grid ω_d ∈ (0, 2π) [rad/sample]
freq_num = 200;                                      % Number of frequency points
omega_d  = linspace(1e-3, 2*pi - 1e-2, freq_num);    % Avoid exactly 0 and 2π
omega_c  = omega_d / sampling_time;                  % Corresponding ω in [rad/s] for bode

% Compute true FRF magnitude and phase on the selected grid
mag   = zeros(freq_num, 1);
phase = zeros(freq_num, 1);
[mag(:,1), phase(:,1), w_out] = bode(Gz, omega_c);

figure
bode(Gz, omega_c);

%% 3- Basic frequency analysis
%%
% Excite the system with single-sine inputs u(k) = sin(ω k) for each
% frequency ω_d, simulate the output, and estimate the FRF magnitude
% from the output amplitude. Compare this basic estimate with the true FRF.

H_mag_bas = [];
for i = omega_d
    T   = 2 * pi / i;                  % Input period (not used further here)
    u_t = sin(i * k);                  % Test input: single sine at frequency i
    y_t = simulate_ARX(u_t, e_t, a1, a2, a3, b1, b2);  % System output
    H_mag_bas = [H_mag_bas; max(y_t)]; % Basic magnitude estimate (peak value)
end

% Plot basic FRF estimate and true FRF (magnitude in dB)
figure
plot(omega_d, 20*log10(H_mag_bas), 'LineWidth', 1.5); hold on
plot(omega_d, 20*log10(mag), '--', 'LineWidth', 1.5);
grid on
set(gca, 'fontsize',20 ,'fontname','Times New Roman')
xlabel('\omega (rad/s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
ylabel('Magnitude [dB]',       'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('Estimated |H(e^{j\omega})| (basic)', 'True |H(e^{j\omega})|', 'Location','Best')

%% 4- Improved frequency analysis (using y_s and y_c with sine input)
%%
% For each test frequency ω, excite the system with
%       u(k) = sin(ω k),
% then project the output y(k) onto sin(ω k) and cos(ω k) over a
% steady-state window to obtain:
%
%   y_s(T) = sum y(k) sin(ω k)
%   y_c(T) = sum y(k) cos(ω k)
%
% From these, estimate the phase and magnitude of the FRF:
%
%   φ(ω)      = atan2(y_c(T), y_s(T))
%   |H(e^{jω})| ≈ 2 y_s(T) / (T cos(φ(ω)))
%
% where T = Tseg is the number of samples in the steady-state interval.

H_mag_imp   = zeros(freq_num,1);  % Estimated FRF magnitude |H(e^{jω})|
H_phase_imp = zeros(freq_num,1);  % Estimated FRF phase φ(ω)

for i = 1:freq_num
    omega = omega_d(i); % Current digital frequency ω

    % Input signal: single sine at frequency ω
    u_t = sin(omega * k);

    % System output for this input
    y_t = simulate_ARX(u_t, e_t, a1, a2, a3, b1, b2);

    % Use only the steady-state part of the response
    y_ss = y_t(end-Nss+1:end);

    % Compute projections onto sin(ωk) and cos(ωk)
    ys = sum( y_ss .* sin(omega * k_ss) );   % y_s(T)
    yc = sum( y_ss .* cos(omega * k_ss) );   % y_c(T)

    % Phase estimate
    phi = atan2(yc, ys);                     % φ(ω)
    H_phase_imp(i) = phi;

    % Magnitude estimate
    H_mag_imp(i) = 2 * ys / (Tseg * cos(phi) + eps);
end

% Plot improved magnitude vs true FRF
figure
plot(omega_d, 20*log10(abs(H_mag_imp)), 'LineWidth', 2); hold on
plot(omega_d, 20*log10(mag), '--', 'LineWidth', 2);
grid on
set(gca, 'fontsize',20 ,'fontname','Times New Roman')
xlabel('\omega (rad/sample)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
ylabel('Magnitude [dB]',       'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('Improved |H(e^{j\omega})| (y_s,y_c)', 'True |H(e^{j\omega})|', 'Location','Best')

% plot Phase comparison: estimated vs true
phase_true_rad = unwrap(phase * pi/180);   % True phase in rad (unwrapped)

figure
plot(omega_d, unwrap(H_phase_imp), 'LineWidth', 2); hold on
plot(omega_d, phase_true_rad, '--', 'LineWidth', 2);
grid on
set(gca, 'fontsize',20 ,'fontname','Times New Roman')
xlabel('\omega (rad/sample)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
ylabel('\phi(\omega) [rad]',   'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('Estimated phase', ...
       'True phase', ...
       'Location','Best')

%% 
%%
H_mag_imp_noise   = zeros(freq_num,1);  % Estimated FRF magnitude |H(e^{jω})|
H_phase_imp_noise = zeros(freq_num,1);  % Estimated FRF phase φ(ω)
H_mag_bas_noise   = zeros(freq_num,1);

for i = 1:freq_num
    omega = omega_d(i); % Current digital frequency ω

    % Input signal: single sine at frequency ω
    u_t = sin(omega * k);

    % System output for this input
    y_t = simulate_ARX(u_t, e_t, a1, a2, a3, b1, b2);

    % Use only the steady-state part of the response
    y_ss = y_t(end-Nss+1:end);

    % Compute projections onto sin(ωk) and cos(ωk)
    ys = sum( y_ss .* sin(omega * k_ss) );   % y_s(T)
    yc = sum( y_ss .* cos(omega * k_ss) );   % y_c(T)

    % Phase estimate
    phi = atan2(yc, ys); % φ(ω)
    H_phase_imp_noise(i) = phi;

    % Magnitude estimate
    H_mag_imp_noise(i) = 2 * ys / (Tseg * cos(phi) + eps);

    H_mag_bas_noise(i) = max(y_t);
end

% Plot improved magnitude vs true FRF
figure
plot(omega_d, 20*log10(abs(H_mag_imp_noise)), 'LineWidth', 2); hold on
plot(omega_d, 20*log10(abs(H_mag_bas_noise)), 'LineWidth', 2); hold on
plot(omega_d, 20*log10(mag), '--', 'LineWidth', 2);
grid on
set(gca, 'fontsize',20 ,'fontname','Times New Roman')
xlabel('\omega (rad/s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
ylabel('Magnitude [dB]', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('Improved |H(e^{j\omega})', 'basic |H(e^{j\omega})',...
    'True |H(e^{j\omega})|', 'Location','Best')

%% 9- FRF estimation with noise, T = multiple of input period

nPeriods  = [50, 100, 200, 1000];   % number of periods to use
Var_ratio = zeros(length(nPeriods),1);

% Choose one test frequency (away from the notch so E_ys is not ~0)
omega0 = 1.0;                          % rad/sample (you can try 0.8, 1.2, ...)

% Period in samples and Monte-Carlo count
Np  = round(2*pi / omega0);            % period in samples
Nmc = 500;                             % number of runs for each T

for it = 1:length(nPeriods)
    j    = nPeriods(it);
    Tseg = j * Np;                     % T is an integer multiple of Np
    kT   = (0:Tseg-1)';                % local time index

    ys_all = zeros(Tseg,1);             % store y_s(T) for each realization

    for r = 1:Tseg
        % Input u(k) = sin(ω0 k)
        u_T = sin(omega0 * kT);

        % System output for this T and noise realization
        y_T = simulate_ARX(u_T, e_t, a1, a2, a3, b1, b2);

        % y_s(T) = sum y(k) sin(ω0 k)
        ys_all(r) = sum( y_T .* sin(omega0 * kT) );
    end

    for i = 1:freq_num
        omega = omega_d(i); % Current digital frequency ω
    
        % Input signal: single sine at frequency ω
        u_t = sin(omega * k);
    
        % System output for this input
        y_t = simulate_ARX(u_t, e_t, a1, a2, a3, b1, b2);
    
        % Use only the steady-state part of the response
        y_ss = y_t(end-Nss+1:end);
    
        % Compute projections onto sin(ωk) and cos(ωk)
        ys = sum( y_ss .* sin(omega * k_ss) );   % y_s(T)
        yc = sum( y_ss .* cos(omega * k_ss) );   % y_c(T)
    
        % Phase estimate
        phi = atan2(yc, ys); % φ(ω)
        H_phase_imp_noise(i) = phi;
    
        % Magnitude estimate
        H_mag_imp_noise(i) = 2 * ys / (Tseg * cos(phi) + eps);
    
        H_mag_bas_noise(i) = max(y_t);
    end

    % Sample mean and variance of y_s(T)
    E_ys   = mean(ys_all);
    Var_ys = var(ys_all, 1);           % population variance

    Var_ratio(it) = Var_ys / abs(E_ys);
end

% Plot Var[y_s(T)] / E[y_s(T)] versus T
T_list = nPeriods * Np * sampling_time;     % experiment length in seconds

figure
plot(T_list, Var_ratio, 'o-', 'LineWidth', 2);
grid on
set(gca, 'fontsize',20 ,'fontname','Times New Roman')
xlabel('T (s)', 'Fontweight','bold', 'fontsize',20, 'fontname','Times New Roman')
ylabel('Var[y_s(T)] / E[y_s(T)]', 'Fontweight','bold', 'fontsize',20, 'fontname','Times New Roman')
title('Effect of experiment length T (multiple of period) on noise')

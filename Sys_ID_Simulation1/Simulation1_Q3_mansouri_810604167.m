clc 
clear 
close all

%% 
% Implementation for System Identification Course - Simulation 1, Task3
%
% Author: [M.M.Mansouri] | Date: [2025-11-9] 
% Email: [mmhdimansouri@gmail.com]29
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


%% 5- Effect of T on identification quality (with noise + Monte Carlo)
%%

% Pick one test frequency 
idx0   = round(freq_num * 0.3);      
omega0 = omega_d(idx0);  % digital frequency (rad/sample)

% True FRF at this frequency (from bode result)
mag_true0 = mag(idx0);  % true magnitude

% Deterministic input for this single frequency (same in all runs)
u_t = sin(omega0 * k); % input

% Different T values (= number of samples in the steady-state window)
T_vec = [200 400 800 1600 3200];        
nT    = length(T_vec);

% Monte Carlo settings
Nsims = 200;  % number of noise realizations

% Store errors: rows = T, columns = realization
mag_err_MC = zeros(nT, Nsims);

for m = 1:Nsims
    % white Gaussian noise with variance = noise_power
    e_t_MC = sqrt(noise_power) * randn(sampling_num,1);

    % noisy output for this realization
    y_t_MC = simulate_ARX(u_t, e_t_MC, a1, a2, a3, b1, b2);

    for iT = 1:nT
        Tseg = T_vec(iT); % current window length
        k_ss = k(end-Tseg+1:end); % time indices of window
        y_ss = y_t_MC(end-Tseg+1:end); % steady-state samples

        % Projections y_s(T), y_c(T)
        ys = sum( y_ss .* sin(omega0 * k_ss) );
        yc = sum( y_ss .* cos(omega0 * k_ss) );

        % Estimated phase and magnitude
        phi_hat   = atan2(yc, ys);             % phase estimate
        H_mag_hat = 2 * ys / (Tseg * cos(phi_hat) + eps);  % mag estimate

        % Magnitude error (in dB) for this realization and T
        mag_err_MC(iT, m) = abs(20*log10(abs(H_mag_hat)) - 20*log10(mag_true0));
    end
end

% Average error over Monte Carlo runs
mag_err_mean = mean(mag_err_MC, 2);

% Simple plot: mean error vs T
figure
plot(T_vec, mag_err_mean, 'o-', 'LineWidth', 2, 'MarkerSize', 8);
grid on
set(gca,'fontsize',18,'fontname','Times New Roman')
xlabel('T (number of samples)', 'Fontweight','bold')
ylabel('Mean |Mag error| [dB]', 'Fontweight','bold')
title(['Effect of T on FRF estimate at \omega_0 = ' num2str(omega0,'%.2f') ' rad/sample'])

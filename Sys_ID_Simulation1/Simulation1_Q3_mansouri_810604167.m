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
noise_power   = 0.001; 

%% 2- True FRF of the System
%%
% 
% z = tf('z', sampling_time); % discrete-time variable z with sample time Ts
% 
% % True ARX transfer function:
% Gz = (b1*z^-1 + b2*z^-2) / (1 - a1*z^-1 - a2*z^-2 - a3*z^-3);
% 
% 
% % freq_bound = [1e-7; 1e2];
% % omega = 2 * pi * logspace(log10(freq_bound(1)), log10(freq_bound(2)), freq_num)';
% 
% % Use ω_d in (-π, π) [rad/sample]
% freq_num = 500;                            % or whatever you want
% omega_d  = linspace(-pi, pi, freq_num)';   % digital frequency
% 
% % simulate True FRF
% mag = zeros(freq_num, 1);
% phase = zeros(freq_num, 1);
% [mag(:, 1), phase(:, 1), ~] = bode(Gz, omega);
% 
% % plot
% figure
% subplot(2, 1, 1)
% plot(log10(omega), 20 * log10(mag), 'Linewidth', 2);
% set(gca, 'fontsize', 20, 'fontname', 'Times New Roman')
% xlabel('t (s)',      'Fontweight', 'bold', 'fontsize', 20, 'fontname', 'Times New Roman')
% ylabel('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname', 'Times New Roman')
% subplot(2, 1, 2)
% plot(log10(omega), phase, 'Linewidth', 2);
% set(gca, 'fontsize', 20, 'fontname', 'Times New Roman')
% xlabel('t (s)',      'Fontweight', 'bold', 'fontsize', 20, 'fontname', 'Times New Roman')
% ylabel('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname', 'Times New Roman')
% grid on
% 
% % plot using ready function
% figure
% bode(Gz, omega);
% grid on;
% title('True FRF of ARX system');

%% Generate input data u_i(t) and noise e(t)
%%

% % 2-1- Generate the noise e(t)
white_noise;
% 
% % Load the noise, which is white Gaussian noise.
% % To modify the code that generates this signal, refer to white_noise.m in the same directory.
% load("data_white_noise.mat",'t','data_white_noise')
% 
% % Extract white-noise signal (used as e(t))
% e_t = data_white_noise.u(:, 2);
% 
% % Plot e(t)
% figure
% plot(t, e_t,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
% ylabel ('white-noise signal e(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

% 2-2- Define the input signals u(t) = cos(wt)


%% 2- True FRF of the System
%%

z = tf('z', sampling_time); % discrete-time variable z with sample time Ts

% True ARX transfer function:
Gz = (b1*z^-1 + b2*z^-2) / (1 - a1*z^-1 - a2*z^-2 - a3*z^-3);

% Normalized digital frequency [0, 2π] rad/sample:
w = linspace(0, 2*pi, 300);   % rad/sample
mag = zeros(length(w), 1);
% plot using ready function
figure
[mag(:, 1), ~, w_out] = bode(Gz, w);
grid on;
title('True FRF of ARX system');

%% Basic Frequency Analysis
%%
e_t = zeros(length(t), 1);
b = [];
for i = w
   T = 2 * pi/i;
   u_t = sin(i * t);
   y_t = simulate_ARX (u_t, e_t, a1, a2, a3, b1, b2);
   b = [b; max(y_t)];
end

% Plot e(t)
figure
plot(w_out, 20 * log10(b),'Linewidth',1.5);hold on 
plot(w_out, 20 * log10(mag),'Linewidth',1.5);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('white-noise signal e(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

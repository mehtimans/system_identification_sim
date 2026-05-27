clc 
clear 
close all

%% 
% Implementation for System Identification Course - Simulation 1, Task 2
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
u_power       = 1;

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

% 2-2- Define the input signals u_i(t)

% Step input
u1_t = ones(size(t));  

% Sine input
u2_t = sin(0.5 * t);

% Multi-sine input (sum of two cosine signals)
u3_t = sqrt(2)*cos(t) + 0.5*cos(0.75*t);

% White-noise input
u4_t = data_white_noise.u(:, 1);

% Plot input signals
figure
plot(t, u4_t,'Linewidth',0.2); hold on
plot(t, u1_t,'Linewidth',3);   hold on
plot(t, u2_t,'Linewidth',3);   hold on
plot(t, u3_t,'Linewidth',3);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('input signals u_i(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('White-noise input', 'Step input', 'Sine input', 'Multi-sine input')

%% 3- Simulate ARX system
%%
% To simulate the output, we use the simulate_ARX function, which maps the
% input u(t) and noise e(t) to the output y(t).

% 3-1- Step response
y1_t = simulate_ARX(u1_t, e_t, a1, a2, a3, b1, b2);

% Plot step response
% figure
% plot(t, y1_t,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% ylabel ('step response y_1(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% title('ARX output for step input')

% 3-2- Output for sine input
y2_t = simulate_ARX(u2_t, e_t, a1, a2, a3, b1, b2);

% Plot output for sine input
% figure
% plot(t, y2_t,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% ylabel ('output y_2(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% title('ARX output for sine input')

% 3-3- Output for multi-sine input
y3_t = simulate_ARX(u3_t, e_t, a1, a2, a3, b1, b2);

% Plot output for white-noise input
% figure
% plot(t, y3_t,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% ylabel ('output y_3(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% title('ARX output for multi-sine input')

% 3-4- Output for white-noise input
y4_t = simulate_ARX(u4_t, e_t, a1, a2, a3, b1, b2);

% Plot output for white-noise input
% figure
% plot(t, y4_t,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% ylabel ('output y_4(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% title('ARX output for white-noise input')

% Plot output signals
figure
plot(t, y4_t,'Linewidth',0.2); hold on
plot(t, y1_t,'Linewidth',3);   hold on
plot(t, y2_t,'Linewidth',3);   hold on
plot(t, y3_t,'Linewidth',3);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('output signals y_i(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('output for white-noise input', 'step response', 'Output for sine input', 'output for multi-sine input')

%% 4- Finding Estimation Window (M)
%%

% 4-1- Create the impulse input
u_impulse_t = zeros(size(t));   % Initialize the input as zeros
u_impulse_t(1) =  1 / sampling_time;        % Set the impulse at t = 1 (unit impulse)

% 4-2- Simulate the impulse response
y_impulse_t = simulate_ARX(u_impulse_t, e_t, a1, a2, a3, b1, b2);

% Plot the impulse response
figure
plot(t, y_impulse_t, 'LineWidth', 2);
set(gca, 'FontSize', 20, 'FontName', 'Times New Roman')
xlabel ('t (s)', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')
ylabel ('Impulse Response', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')

% 4-3- From the impulse response plot, we observe that the system output
% converges after approximately 100 steps. Therefore, we choose M = 100
M = 200;

%% 5- Compute Cross-Correlation and Auto-Correlation for each inputs
%%

% The following steps compute the **Cross-Correlation** and **Auto-Correlation** 
% for each input signal (step input, sine input, multi-sine input, and white-noise input). 
% We use the functions `Cross_Correlation_vec` and `Auto_Correlation_matrix`

% 5-1- Cross-Correlation and Auto-Correlation for Step input
r1_hat_yu = Cross_Correlation_vec(u1_t, y1_t, M);
[R1_hat_u, ~] = Auto_Correlation_matrix(u1_t, M);

% 5-2- Cross-Correlation and Auto-Correlation for sine input
r2_hat_yu = Cross_Correlation_vec(u2_t, y2_t, M);
[R2_hat_u, ~] = Auto_Correlation_matrix(u2_t, M);

% 5-3- Cross-Correlation and Auto-Correlation for multi-sine input
r3_hat_yu = Cross_Correlation_vec(u3_t, y3_t, M);
[R3_hat_u, ~] = Auto_Correlation_matrix(u3_t, M);

% 5-4- Cross-Correlation and Auto-Correlation for white-noise input
r4_hat_yu = Cross_Correlation_vec(u4_t, y4_t, M);
[R4_hat_u, ~] = Auto_Correlation_matrix(u4_t, M);

%% 6- Reconstruct outputs using estimated impulse responses
%%

% 6-1- Output reconstruction for step input
h_hat_1  = R1_hat_u \ r1_hat_yu;        % Estimated impulse response (from step data)
y1_hat_t = conv(h_hat_1, u1_t);        % Discrete-time convolution ŷ = ĥ * u
y1_hat_t = y1_hat_t(1:sampling_num);   % Keep the same length as original data

% Plot true and reconstructed output (step input)
figure
plot(t, y1_t,     'Linewidth', 2); hold on
plot(t, y1_hat_t, 'Linewidth', 2);
set(gca, 'fontsize', 20, 'fontname', 'Times New Roman')
xlabel('t (s)',      'Fontweight', 'bold', 'fontsize', 20, 'fontname', 'Times New Roman')
ylabel('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname', 'Times New Roman')
legend('True noisy output (step input)', 'Estimated output')
grid on


% 6-2- Output reconstruction for sine input
h_hat_2  = R2_hat_u \ r2_hat_yu;        % Estimated impulse response (from sine data)
y2_hat_t = conv(h_hat_2, u2_t);
y2_hat_t = y2_hat_t(1:sampling_num);

% Plot true and reconstructed output (sine input)
figure
plot(t, y2_t,     'Linewidth', 2); hold on
plot(t, y2_hat_t, 'Linewidth', 2);
set(gca, 'fontsize', 20, 'fontname', 'Times New Roman')
xlabel('t (s)',      'Fontweight', 'bold', 'fontsize', 20, 'fontname', 'Times New Roman')
ylabel('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname', 'Times New Roman')
legend('True noisy output (sine input)', 'Estimated output')
grid on


% 6-3- Output reconstruction for multi-sine input
h_hat_3  = R3_hat_u \ r3_hat_yu;        % Estimated impulse response (from multi-sine data)
y3_hat_t = conv(h_hat_3, u3_t);
y3_hat_t = y3_hat_t(1:sampling_num);

% Plot true and reconstructed output (multi-sine input)
figure
plot(t, y3_t,     'Linewidth', 2); hold on
plot(t, y3_hat_t, 'Linewidth', 2);
set(gca, 'fontsize', 20, 'fontname', 'Times New Roman')
xlabel('t (s)',      'Fontweight', 'bold', 'fontsize', 20, 'fontname', 'Times New Roman')
ylabel('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname', 'Times New Roman')
legend('True noisy output (multi-sine input)', 'Estimated output')
grid on


% 6-4- Output reconstruction for white-noise input
h_hat_4  = R4_hat_u \ r4_hat_yu;        % Estimated impulse response (from white-noise data)
y4_hat_t = conv(h_hat_4, u4_t);
y4_hat_t = y4_hat_t(1:sampling_num);

% Plot true and reconstructed output (white-noise input)
figure
plot(t, y4_t,     'Linewidth', 2); hold on
plot(t, y4_hat_t, 'Linewidth', 2);
set(gca, 'fontsize', 20, 'fontname', 'Times New Roman')
xlabel('t (s)',      'Fontweight', 'bold', 'fontsize', 20, 'fontname', 'Times New Roman')
ylabel('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname', 'Times New Roman')
legend('True noisy output (white-noise input)', 'Estimated output')
grid on

% Plot 
figure
plot(t(1:M+1) ,h_hat_1,'Linewidth',0.2); hold on
plot(t(1:M+1) ,h_hat_2,'Linewidth',3);   hold on
plot(t(1:M+1), h_hat_3,'Linewidth',3);   hold on
plot(t(1:M+1), h_hat_4,'Linewidth',3);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('impulse response', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend( 'impulse response for step input', 'impulse response for sine input', 'impulse response for multi-sin input', 'impulse response for white-noise input')


clc 
clear 
close all

%% 
% Implementation for System Identification Course - Simulation 1, Task 1
%
% Author: [M.M.Mansouri] | Date: [2025-11-25] 
% Email: [mmhdimansouri@gmail.com]

%% 1- Parameters
%%
% Experiment specifications such as sampling time, duration, and other relevant parameters.
Experiment_specifications;

% Student number: 810604167 
a = 1.09;
b = 2.31;
c = 3.35;

% Override some of the parameters
sampling_num = 500;                 % Number of samples 
sampling_time = 0.02;               % Sampling time [seconds]
sampling_rate = 1 / sampling_time;  % Sampling frequency [Hz]
duration = sampling_num / sampling_rate; % Duration of the signal [seconds]
noise_power = 0.001; 

%% 2- Define the system
%%
% Define Laplace variable 
s = tf('s');  

% Define transfer function
G = (s - a) / ((s + b) * (s + c));

%% 3- Generate input data u(t) and noise v(t)
%%

% 3-1- Generate the noise v(t)
white_noise;

% Load the noise, which is white Gaussian noise
% To modify the code that generates this signal, refer to white_noise.m in the same directory.
load("data_white_noise.mat",'t','data_white_noise')

% Extract white-noise signal
v_t = data_white_noise.u(:, 2);

% Plot v_t
figure
plot(t, v_t,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('white-noise signal v(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

% 3-2- Define the deterministic input u(t)
% Step input
u_step_t = ones(size(t));  

%% 4- Simulate the system
%%
% Simulate the system response to both inputs using lsim.
% Since both u(t) and v(t) affect the system, we can use lsim to simulate their combined effect.

% Calculate the output for each input independently
y_step = lsim(G, u_step_t, t);  % Response to the step input u_step(t)
y_v    = lsim(G, v_t,      t);  % Response to the noise input v(t)

% Total output obtained as the sum of the two independent outputs
y_step_noisy = y_step + y_v;

% Plot the simulated system 
figure
plot(t, y_step,'Linewidth',2);
hold on
plot(t, y_step_noisy,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('Step response without noise', 'Step response with noise')

%% 5- Impulse-response identification (الف)
%%

% 5-1- Create the impulse input 
u_impulse_t = zeros(size(t));
u_impulse_t(1) = 1 / sampling_time;

% Plot impulse input
figure
plot(t, u_impulse_t,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('impulse input u(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

% 5-2- Simulate the impulse response
y_impulse = lsim(G, u_impulse_t, t);
y_impulse_noisy = y_impulse + y_v;

% Plot the impulse response
figure
plot(t, y_impulse,'Linewidth',2);
hold on
plot(t, y_impulse_noisy,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname', 'Times New Roman')
legend('Impulse response without noise', 'Impulse response with noise')

% 5-3- Use the impulse response to estimate the step response
y_step_hat = sampling_time * conv(y_impulse_noisy, u_step_t);  % Discrete-time convolution
y_step_hat = y_step_hat(1:sampling_num);                       % Keep the same length

% Plot the estimated and true step responses
figure
plot(t, y_step_noisy,'Linewidth',2);
hold on
plot(t, y_step_hat,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('True noisy step response', 'Estimated step response from impulse')

%% 6- System identification with a first-order transfer function (ب)
%%

K   = 0.11;  % DC gain
T_L_7_3 = 0.0;   % System delay [sec]
tau = 0.09;  % Time constant [sec]

G_hat_1 = (K * exp(-T_L_7_3 * s)) / (tau * s + 1);  % First-order transfer function 

y_step_hat_1 = lsim(G_hat_1, u_step_t, t);  % Response of identified first-order model

% Plot the true and identified step responses 
figure
plot(t, y_step_noisy,'Linewidth',2);
hold on
plot(t, y_step_hat_1,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('Noisy step response of true system', 'Step response of first-order model')
% axis([0 4 -0.15 0.15])

%% 7- System identification with a higher-order system (ج)
%%

% 7-1- Define new transfer function (second-order dynamics with an extra pole)
G2 = (s - 1.5) / ((s^2 + 2.5 * s + 4.2) * (s + 2.5));

% Calculate the output for each input independently
y2_step = lsim(G2, u_step_t, t);  % Response to the step input u_step(t)
y2_v    = lsim(G2, v_t,      t);  % Response to the noise input v(t)

% Total output obtained as the sum of the two independent outputs
y2_step_noisy = y2_step + y2_v;

save('GG','y2_step_noisy');

% Plot step responses with and without noise for G2
figure
plot(t, y2_step,'Linewidth',2);
hold on
plot(t, y2_step_noisy,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('Step response without noise G_2(s)', 'Step response with noise G_2(s)')

% 7-2- identification of G2 with first-order transfer function 
K_7_2   = 0.04;  % DC gain
T_L_7_2 = 0.06;   % System delay [sec]
tau_7_2 = 0.22;  % Time constant [sec]

G_hat_7_2 = (K_7_2 * exp(-T_L_7_2 * s)) / (tau_7_2 * s + 1);  % First-order transfer function 

y_step_hat_7_2 = lsim(G_hat_7_2, u_step_t, t);  % Response of identified first-order model

% Plot the true and identified step responses 
figure
plot(t, y2_step_noisy,'Linewidth',2);
hold on
plot(t, y_step_hat_7_2,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('Noisy step response of G_2(s)', 'Step response of first-order model')

% 7-3- identification of G2 with Second-order transfer function
K_7_3 = 0.042;
T1_7_3 = 0.12; % 1.45
T2_7_3 = 0.19; % 2.45
T_L_7_3 = 0.02; % System delay [sec]

% Define the second-order transfer function with delay
G_hat_7_3 = (K_7_3 * exp(-T_L_7_3 * s)) / ((T1_7_3 * s + 1)*(T2_7_3 * s + 1));

y_step_hat_7_3 = lsim(G_hat_7_3, u_step_t, t);  % Response of identified first-order model

% Plot the true and identified step responses 
figure
plot(t, y2_step_noisy,'Linewidth',2);
hold on
plot(t, y_step_hat_7_3,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('Noisy step response of G_2(s)', 'Step response of second-order model')

%% 8- Second-order identification for G2
%%

% 8-1-
% Given peak data from 
y_max1_8_1 =  0.03628;   % First maximum
t_max1_8_1 =  0.5812;    % Time of first maximum [s]
y_max2_8_1 = -0.14178;   % Second maximum (local max on the negative side)
t_max2_8_1 =  5.0701;    % Time of second maximum [s]

% Steady-state value (DC gain) of the response
K_8_1 = -0.14;  

% Deviations of peaks from steady state
x1 = abs(y_max1_8_1 - K_8_1);
x2 = abs(y_max2_8_1 - K_8_1);

% Damping ratio zeta (using log decrement formula)
zeta = log(x1/x2) / sqrt(4*pi^2 + log(x1/x2)^2);   % ≈ 0.6107

% Damped period and damped natural frequency
Td = t_max2_8_1 - t_max1_8_1;   % ≈ 4.4890 s
Wd = 2*pi / Td;                 % ≈ 1.3997 rad/s

% Natural frequency
wn = Wd / sqrt(1 - zeta^2);     % ≈ 1.7676 rad/s

% Numerator gain (keeps the correct steady-state value)
K_num_8_1 = K_8_1 * wn^2;       % ≈ -0.4474

% Delay (still assumed zero)
T_L_8_1 = 0.0;
 
% % Define the second-order transfer function with delay
G_hat_8_1 = (K_num_8_1 * exp(-T_L_8_1 * s)) / (s^2 + 2 * zeta * wn * s + wn^2); 

y_step_hat_8_1 = lsim(G_hat_8_1, u_step_t, t);  % Response of identified Second-order model

% Plot the true and identified step responses 
figure
plot(t, y2_step_noisy,'Linewidth',2);
hold on
plot(t, y_step_hat_8_1,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel('output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('Noisy step response of G_2(s)', 'Step response of second-order model')

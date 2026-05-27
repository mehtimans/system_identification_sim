clc 
clear 
close all

%% 
% Implementation for System Identification Course - Simulation 4: Q1
%
% Author: [M.M.Mansouri] | Date: [2026-02-13] 
% Email: [mmhdimansouri@gmail.com]

%% 1- Parameters
%%

% Experiment specifications such as sampling time, duration, and other relevant parameters.
Experiment_specifications;

% Override some of the parameters
sampling_num = 5000;                 % Number of samples 
sampling_time = 0.01;               % Sampling time [seconds]
sampling_rate = 1 / sampling_time;  % Sampling frequency [Hz]
duration = sampling_num / sampling_rate; % Duration of the signal [seconds]
noise_power = 0.07; 
u_power = 0.007;
t = ((0:sampling_num-1) * sampling_time).'; % Time vector 
index = (0:sampling_num-1)'; % index vector

%% 2- Generate input data u_i(t) and noise e(t)
%%

% 2-1- Step input
step_signal = ones(size(t));  

% Plot Step input
% figure
% plot(t, step_signal,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
% ylabel ('step signal', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

% 2-2- PRBS input 
clockTime = 1; 
B = 1/clockTime;
band = [0 B];
range = [-1 1];  
% [Band]: When the "band" parameter is specified, it indicates that the 
% generated input signal should have energy concentrated within a specific frequency band.
% [Range]:it specifies the amplitude range of the input signal.  
prbs_signal = idinput(sampling_num,'prbs', band, range);

% Plot PRBS input
% figure
% plot(t, prbs_signal,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
% ylabel ('PRBS signal', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% axis([0 5 -1 1])


% 2-3- Generate the noise e(t)
white_noise;

% Load the noise, which is white Gaussian noise.
% To modify the code that generates this signal, refer to white_noise.m in the same directory.
load("data_white_noise.mat",'data_white_noise')

% Extract white-noise signal (used as e(t))
e_t = data_white_noise.u(:, 2);

% Plot step response
% figure
% plot(t, e_t,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% ylabel ('step response', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

%% 3- simulate the system 
%%

% 3-1- Simulate the system with white noise 
% True ARX model parameters (na=3, nb=2, nk=1)
a1 = 0.25;
a2 = -0.02;
a3 = 0.01;
b1 = 0.6;
b2 = 0.8;

% Scale PRBS input to satisfy noise-to-input ratio: var(e)/var(u) = 0.1
ratio_e_to_u = 0.1;                         
var_u_des = var(e_t) / ratio_e_to_u;        % desired input variance

u_prbs = prbs_signal * sqrt(var_u_des / var(prbs_signal));  % scaled PRBS input

% Simulate output: y(k)=a1 y(k-1)+a2 y(k-2)+a3 y(k-3)+b1 u(k-1)+b2 u(k-2)+e(k)
y_prbs = zeros(sampling_num, 1);

for k = 4:sampling_num
    y_prbs(k) = a1*y_prbs(k-1) + a2*y_prbs(k-2) + a3*y_prbs(k-3) + ...
                b1*u_prbs(k-1) + b2*u_prbs(k-2) + e_t(k);
end

% Plot simulated output for PRBS excitation
figure
plot(t, y_prbs,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)', 'Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('PRBS response', 'Fontweight','bold','fontsize',20,'fontname','Times New Roman')
grid on

% 3-2- simulate the system with colored noise: e(k) + c1*e(k-1)

c1 = 0.5;  % choose c1 

y_prbs_c = zeros(sampling_num, 1);

for k = 4: sampling_num
    y_prbs_c(k) = a1*y_prbs_c(k-1) + a2*y_prbs_c(k-2) + a3*y_prbs_c(k-3) + ...
                  b1*u_prbs(k-1)  + b2*u_prbs(k-2)  + e_t(k) + c1*e_t(k-1);
end

% Plot simulated output 
figure
plot(t, y_prbs_c,'Linewidth',2); grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('PRBS response (colored noise)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
title('Output with e(k) + c1 e(k-1)')


%% 4- Recursive Least Squares (RLS) estimation 
%%

% Selecting input and output
U_RLS = u_prbs;
Y_RLS = y_prbs;

n_theta = 5; % [a1 a2 a3 b1 b2]
lambda  = 1; % =1 no forgetting (try 0.995 if you want)

P = 1e5 * eye(n_theta); % initial covariance
theta = zeros(n_theta,1); % initial parameters

theta_hist = zeros(n_theta, sampling_num);

for k = 4: sampling_num
    
    % Regression vector for your equation 
    phi = [ Y_RLS(k-1);
            Y_RLS(k-2);
            Y_RLS(k-3);
            U_RLS(k-1);
            U_RLS(k-2) ];
    
    % RLS gain
    den = lambda + phi.' * P * phi;
    K   = (P * phi) / den;
    
    % Parameter update
    eps = Y_RLS(k) - phi.' * theta;
    theta = theta + K * eps;
    
    % Covariance update
    P = (P - K * phi.' * P) / lambda;
    
    theta_hist(:,k) = theta;
end

theta_rls_final = theta;

% Plot estimated parameters
figure
plot(t, theta_hist.', 'LineWidth', 1.5); grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('\theta','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
legend('a1','a2','a3','b1','b2','Location','best')

% Final estimated parameters
disp('RLS final estimate [a1 a2 a3 b1 b2] = ')
disp(theta_rls_final.')

%% 5- Recursive Instrumental Variable (RIV) estimation
%%

% Uses instrument z(k) built from predicted noise-free output x_hat(k)

% Selecting input and output
U_RIV = u_prbs;
Y_RIV = y_prbs;

lambda  = 1;                      % forgetting factor (keep 1 if not asked otherwise)

P = 1e5 * eye(n_theta);           % initial covariance
theta = zeros(n_theta, 1);         % initial parameter estimate
theta_hist_riv = zeros(n_theta, sampling_num);

% Estimated noise-free output (instrument output)
x_hat = zeros(sampling_num, 1);

for k = 4: sampling_num
    
    % Regressor using measured output y
    phi = [ Y_RIV(k-1);
            Y_RIV(k-2);
            Y_RIV(k-3);
            U_RIV(k-1);
            U_RIV(k-2) ];
    
    % Instrument vector using estimated noise-free output x_hat
    z = [ x_hat(k-1);
          x_hat(k-2);
          x_hat(k-3);
          U_RIV(k-1);
          U_RIV(k-2) ];
    
    % RIV gain (note: phi' P z is scalar)
    den = lambda + phi.' * P * z;
    K   = (P * z) / den;
    
    % Innovation / prediction error (still uses phi and measured y)
    eps = Y_RIV(k) - phi.' * theta;
    
    % Parameter update
    theta = theta + K * eps;
    
    % Covariance update
    P = (P - K * phi.' * P) / lambda;
    
    % Update noise-free output estimate using current theta and instrument regressor
    z_pred = [ x_hat(k-1);
               x_hat(k-2);
               x_hat(k-3);
               U_RIV(k-1);
               U_RIV(k-2) ];
    x_hat(k) = z_pred.' * theta;
    
    theta_hist_riv(:,k) = theta;
end

theta_riv_final = theta;

% Plot parameter convergence
figure
plot(t, theta_hist_riv.', 'LineWidth', 1.5); grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('\theta','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
title('RIV Estimated Parameters')
legend('a1','a2','a3','b1','b2','Location','best')

% Final estimates
disp('RIV final estimate [a1 a2 a3 b1 b2] = ')
disp(theta_riv_final.')

%% 6- Kalman Filter (KF) estimation
%%

% Parameter-state model:
%   theta(k) = theta(k-1) + w(k) 
%   y(k)     = phi(k)'*theta(k) + v(k)

% Selecting input and output
U_KF = u_prbs;
Y_KF = y_prbs;


theta = zeros(n_theta,1); % initial parameter estimate
P = 1e5 * eye(n_theta); % initial covariance

Q = 1e-8 * eye(n_theta);  % process noise covariance
R = var(e_t); % measurement noise variance

theta_hist_kf = zeros(n_theta, sampling_num);

for k = 4: sampling_num
    
    % Regressor vector phi(k) for your ARX model
    phi = [ Y_KF(k-1);
            Y_KF(k-2);
            Y_KF(k-3);
            U_KF(k-1);
            U_KF(k-2) ];
    
    % Predict 
    theta_bar = theta;
    P_bar = P + Q;
    
    % Update
    S = phi.' * P_bar * phi + R; % innovation covariance
    K = (P_bar * phi) / S; % Kalman gain
    
    eps = Y_KF(k) - phi.' * theta_bar; % innovation
    theta = theta_bar + K * eps; % state update
    P = (eye(n_theta) - K * phi.') * P_bar; % covariance update
    
    theta_hist_kf(:,k) = theta;
end

theta_kf_final  = theta;

% Plot parameter convergence
figure
plot(t, theta_hist_kf.', 'LineWidth', 1.5); grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('\theta','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
title('KF Estimated Parameters')
legend('a1','a2','a3','b1','b2','Location','best')

% Final estimates
disp('KF final estimate [a1 a2 a3 b1 b2] = ')
disp(theta_kf_final.')





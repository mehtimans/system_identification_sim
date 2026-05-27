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

% 2-4- sin input 
w = 10;
sin_signal = sin(w*t);

% Plot sin input
figure
plot(t, sin_signal,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('sin signal', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% axis([0 5 -1 1])

% 2-4- Generate the noise e(t)
white_noise;

% Load the noise, which is white Gaussian noise.
% To modify the code that generates this signal, refer to white_noise.m in the same directory.
load("data_white_noise.mat",'data_white_noise')

% Extract white-noise signal (used as e(t))
e_t = data_white_noise.u(:, 2);
sigma2 = var(e_t); 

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
u_step = step_signal * 0.84;
u_sin = sin_signal * 0.84;
% Simulate output: y(k)=a1 y(k-1)+a2 y(k-2)+a3 y(k-3)+b1 u(k-1)+b2 u(k-2)+e(k)
u_sim = u_sin;
y_sim = zeros(sampling_num, 1);

for k = 4:sampling_num
   y_sim(k) = a1*y_sim(k-1) + a2*y_sim(k-2) + a3*y_sim(k-3) + ...
                b1*u_sim(k-1) + b2*u_sim(k-2) + e_t(k);
end

% Plot simulated output for PRBS excitation
figure
plot(t, y_sim,'Linewidth',2);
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
U_RLS = u_sim;
Y_RLS = y_prbs_c;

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
axis([0 50 -1 2])

P_rls_final = P;
Cov_theta_rls = sigma2 * P_rls_final;       % approx Cov(theta_hat)
Std_theta_rls = sqrt(diag(Cov_theta_rls));  % per-parameter std

% Final estimated parameters
disp('RLS final estimate [a1 a2 a3 b1 b2] = ')
disp(theta_rls_final.')
disp('Estimation Error of RLS')
disp(Std_theta_rls.')

%% 4-2- Effect of initial conditions (theta0, P0, y0) on recursive estimation
%%

theta_true = [a1; a2; a3; b1; b2];   % for your ARX(na=3, nb=2)

% Change initial output conditions of the PLANT (simulation) 
% Case y0 = 0 (your usual case)
y0_case1 = [0; 0; 0];

% Case y0 != 0 (nonzero initial output)
y0_case2 = [0.5; -0.2; 0.1];

% Build two output datasets (same input/noise, different y(1:3))
y_case1 = zeros(sampling_num,1);
y_case1(1:3) = y0_case1;

y_case2 = zeros(sampling_num,1);
y_case2(1:3) = y0_case2;

for k = 4:sampling_num
    y_case1(k) = a1*y_case1(k-1) + a2*y_case1(k-2) + a3*y_case1(k-3) + ...
                 b1*u_sim(k-1)   + b2*u_sim(k-2)   + e_t(k);

    y_case2(k) = a1*y_case2(k-1) + a2*y_case2(k-2) + a3*y_case2(k-3) + ...
                 b1*u_sim(k-1)   + b2*u_sim(k-2)   + e_t(k);
end

% Pick which dataset you want to identify (compare both)
Y_RLS = y_case1;   % later set to y_case2 and repeat
U_RLS = u_sim;

% Change theta(0) and P(0) in RLS 
lambda = 1;
n_theta = 5;

cases(1).name   = 'theta0=0, P0=1e5I';
cases(1).theta0 = zeros(n_theta,1);
cases(1).P0     = 1e5*eye(n_theta);

cases(2).name   = 'theta0=ones, P0=1e5I';
cases(2).theta0 = ones(n_theta,1);
cases(2).P0     = 1e5*eye(n_theta);

cases(3).name   = 'theta0=0, P0=1e2I (small P0)';
cases(3).theta0 = zeros(n_theta,1);
cases(3).P0     = 1e2*eye(n_theta);

cases(4).name   = 'theta0=0, P0=1e8I (large P0)';
cases(4).theta0 = zeros(n_theta,1);
cases(4).P0     = 1e8*eye(n_theta);

figure; hold on; grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('||\theta - \theta_{true}||_2','Fontweight','bold','fontsize',20,'fontname','Times New Roman')

for ic = 1:numel(cases)

    theta = cases(ic).theta0;
    P     = cases(ic).P0;

    theta_hist = zeros(n_theta, sampling_num);

    for k = 4:sampling_num

        phi = [ Y_RLS(k-1);
                Y_RLS(k-2);
                Y_RLS(k-3);
                U_RLS(k-1);
                U_RLS(k-2) ];

        den = lambda + phi.'*P*phi;
        K   = (P*phi)/den;

        eps = Y_RLS(k) - phi.'*theta;
        theta = theta + K*eps;

        P = (P - K*phi.'*P)/lambda;

        theta_hist(:,k) = theta;
    end

    err_norm = vecnorm(theta_hist - theta_true, 2, 1);  % 2-norm error vs time
    plot(t, err_norm, 'LineWidth', 1.5, 'DisplayName', cases(ic).name);
end

legend('Location','best')



%% 5- Recursive Instrumental Variable (RIV) estimation
%%

% Uses instrument z(k) built from predicted noise-free output x_hat(k)

% Selecting input and output
U_RIV = u_sim;
Y_RIV = y_prbs_c;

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

P_riv_final = P;
Cov_theta_riv = sigma2 * P_riv_final;    
Std_theta_riv = sqrt(diag(Cov_theta_riv));

% Plot parameter convergence
figure
plot(t, theta_hist_riv.', 'LineWidth', 1.5); grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('\theta','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
% title('RIV Estimated Parameters')
legend('a1','a2','a3','b1','b2','Location','best')
axis([0 50 -1 2])

% Final estimates
disp('RIV final estimate [a1 a2 a3 b1 b2] = ')
disp(theta_riv_final.')
disp('Estimation Error of RIV')
disp(Std_theta_riv.')

%% 6- Kalman Filter (KF) estimation
%%

% Parameter-state model:
%   theta(k) = theta(k-1) + w(k) 
%   y(k)     = phi(k)'*theta(k) + v(k)

% Selecting input and output
U_KF = u_sim;
Y_KF = y_prbs_c;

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

P_kf_final = P;
Cov_theta_kf = P_kf_final;          
Std_theta_kf = sqrt(diag(Cov_theta_kf));

% Plot parameter convergence
figure
plot(t, theta_hist_kf.', 'LineWidth', 1.5); grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('\theta','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
% title('KF Estimated Parameters')
legend('a1','a2','a3','b1','b2','Location','best')
axis([0 50 -1 2])

% Final estimates
disp('KF final estimate [a1 a2 a3 b1 b2] = ')
disp(theta_kf_final.')
disp('Estimation Error of KF')
disp(Std_theta_kf.')


%% 7- Effect of forgetting factor (lambda) on convergence speed & oscillations
%%

% Choose identification dataset (change if you want)
U_ID = u_sim;
Y_ID = y_prbs_c;      % (colored-noise case)  -> you can set to y_sim if desired

theta_true = [a1; a2; a3; b1; b2];
n_theta    = numel(theta_true);

lambda_list = [1.0 0.999 0.995 0.99 0.98];     % try also 0.97, 0.95 if needed
win = 500;                                     % last samples window for oscillation measure
tol = 0.02;                                    % convergence threshold for ||theta-theta_true||2

% RLS with different lambdas
errnorm_rls = zeros(numel(lambda_list), sampling_num);
osc_rls_meanstd = zeros(numel(lambda_list),1);
tconv_rls = nan(numel(lambda_list),1);

theta_hist_store_rls = zeros(n_theta, sampling_num, numel(lambda_list));

for i = 1:numel(lambda_list)
    lambda = lambda_list(i);

    P = 1e5 * eye(n_theta);
    theta = zeros(n_theta,1);
    theta_hist = zeros(n_theta, sampling_num);

    for k = 4:sampling_num
        phi = [ Y_ID(k-1);
                Y_ID(k-2);
                Y_ID(k-3);
                U_ID(k-1);
                U_ID(k-2) ];

        den = lambda + phi.' * P * phi;
        K   = (P * phi) / den;

        eps = Y_ID(k) - phi.' * theta;
        theta = theta + K * eps;

        P = (P - K * phi.' * P) / lambda;

        theta_hist(:,k) = theta;
    end

    theta_hist_store_rls(:,:,i) = theta_hist;

    e = vecnorm(theta_hist - theta_true, 2, 1);
    errnorm_rls(i,:) = e;

    idx = find(e < tol, 1, 'first');
    if ~isempty(idx), tconv_rls(i) = t(idx); end

    theta_ss = theta_hist(:, end-win+1:end);
    osc_rls_meanstd(i) = mean(std(theta_ss, 0, 2));   % mean std of parameters in steady window
end

figure; hold on; grid on
set(gca,'fontsize',20,'fontname','Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('||\theta - \theta_{true}||_2','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
% title('RLS: effect of forgetting factor \lambda')
for i = 1:numel(lambda_list)
    plot(t, errnorm_rls(i,:), 'LineWidth', 1.5, 'DisplayName', ['\lambda=' num2str(lambda_list(i))]);
end
legend('Location','best')

T_RLS_lambda = table(lambda_list(:), tconv_rls, osc_rls_meanstd, ...
    'VariableNames', {'lambda','t_conv_s','mean_std_lastWin'});
disp('---- RLS: lambda effect summary ----')
disp(T_RLS_lambda)

% RIV with different lambdas
errnorm_riv = zeros(numel(lambda_list), sampling_num);
osc_riv_meanstd = zeros(numel(lambda_list),1);
tconv_riv = nan(numel(lambda_list),1);

theta_hist_store_riv = zeros(n_theta, sampling_num, numel(lambda_list));

for i = 1:numel(lambda_list)
    lambda = lambda_list(i);

    P = 1e5 * eye(n_theta);
    theta = zeros(n_theta,1);
    theta_hist = zeros(n_theta, sampling_num);

    x_hat = zeros(sampling_num,1);

    for k = 4:sampling_num

        phi = [ Y_ID(k-1);
                Y_ID(k-2);
                Y_ID(k-3);
                U_ID(k-1);
                U_ID(k-2) ];

        z = [ x_hat(k-1);
              x_hat(k-2);
              x_hat(k-3);
              U_ID(k-1);
              U_ID(k-2) ];

        den = lambda + phi.' * P * z;
        K   = (P * z) / den;

        eps = Y_ID(k) - phi.' * theta;
        theta = theta + K * eps;

        P = (P - K * phi.' * P) / lambda;

        % update instrument output (noise-free estimate)
        z_pred = [ x_hat(k-1);
                   x_hat(k-2);
                   x_hat(k-3);
                   U_ID(k-1);
                   U_ID(k-2) ];
        x_hat(k) = z_pred.' * theta;

        theta_hist(:,k) = theta;
    end

    theta_hist_store_riv(:,:,i) = theta_hist;

    e = vecnorm(theta_hist - theta_true, 2, 1);
    errnorm_riv(i,:) = e;

    idx = find(e < tol, 1, 'first');
    if ~isempty(idx), tconv_riv(i) = t(idx); end

    theta_ss = theta_hist(:, end-win+1:end);
    osc_riv_meanstd(i) = mean(std(theta_ss, 0, 2));
end

figure; hold on; grid on
set(gca,'fontsize',20,'fontname','Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('||\theta - \theta_{true}||_2','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
% title('RIV: effect of forgetting factor \lambda')
for i = 1:numel(lambda_list)
    plot(t, errnorm_riv(i,:), 'LineWidth', 1.5, 'DisplayName', ['\lambda=' num2str(lambda_list(i))]);
end
legend('Location','best')

T_RIV_lambda = table(lambda_list(:), tconv_riv, osc_riv_meanstd, ...
    'VariableNames', {'lambda','t_conv_s','mean_std_lastWin'});
disp('---- RIV: lambda effect summary ----')
disp(T_RIV_lambda)




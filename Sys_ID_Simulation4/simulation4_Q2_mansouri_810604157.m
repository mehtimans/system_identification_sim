clc 
clear 
close all

%% 
% Implementation for System Identification Course - Simulation 4: Q2
%
% Author: [M.M.Mansouri] | Date: [2026-02-13] 
% Email: [mmhdimansouri@gmail.com]

%% 1- Parameters
%%

% Experiment specifications such as sampling time, duration, and other relevant parameters.
Experiment_specifications;

% Override some of the parameters
sampling_num = 20000;                 % Number of samples 
sampling_time = 0.01;               % Sampling time [seconds]
sampling_rate = 1 / sampling_time;  % Sampling frequency [Hz]
duration = sampling_num / sampling_rate; % Duration of the signal [seconds]
noise_power = 0.0085; 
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
clockTime = 5; 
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
sigma2 = var(e_t); 

% Plot step response
% figure
% plot(t, e_t,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% ylabel ('step response', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

%% 3- simulate the system 
%%

% choosing input 
% u0  = 1.0;          % DC bias
% amp = 0.2;          % PRBS amplitude
% u_t = u0 + amp*prbs_signal(:);   % u in [0.8, 1.2]
u_t = 0.15 * step_signal;


% initial conditions: [x(0); xdot(0)]
x0 = [0; 0];

% ODE function: state = [x; xd]
odefun = @(tt, xx) nonlinear_ode(tt, xx, t, u_t, e_t);

% solve
opts = odeset('RelTol',1e-6,'AbsTol',1e-8,'MaxStep',sampling_time);
[ts, xs] = ode45(odefun, t, x0, opts);

% output (usually measured output is position)
x  = xs(:,1);
xd = xs(:,2);
y_t = x;

% Plot simulated output for PRBS excitation
figure
plot(ts, y_t,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)', 'Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('PRBS response', 'Fontweight','bold','fontsize',20,'fontname','Times New Roman')
grid on

%% 4- ARMAX identification using Recursive Extended Least Squares (RELS)
%%

% 4-1-
% Selecting input and output
u_RELS = u_t; % input
y_RELS = y_t; % output

na = 3; nb = 2; nk = 1; nc = 1; % ARMAX orders
n_theta = na + nb + nc; % [a1 a2 a3 b1 b2 c1]

lambda = 1; % forgetting factor

P = 1e5 * eye(n_theta); % initial covariance
theta = zeros(n_theta,1); % initial parameters
theta_hist = zeros(n_theta, sampling_num);

% store prediction error
ehat = zeros(sampling_num, 1);

for k = 4: sampling_num

    % regressor (measured past y and u, plus past predicted error)
    phi = [ y_RELS(k-1);
            y_RELS(k-2);
            y_RELS(k-3);
            u_RELS(k-1);
            u_RELS(k-2);
            ehat(k-1) ];  % MA(1) part

    % one-step-ahead prediction error
    yhat = phi.' * theta;
    ehat(k) = y_RELS(k) - yhat;

    % RELS update
    den = lambda + phi.' * P * phi;
    K   = (P * phi) / den;

    theta = theta + K * ehat(k);
    P = (P - K * phi.' * P) / lambda;

    theta_hist(:,k) = theta;
end

theta_rels_final = theta;

% Plot estimated parameters
figure
plot(t, theta_hist.', 'LineWidth', 1.5); grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('\theta','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
% title('ARMAX (RELS) Estimated Parameters')
legend('a1','a2','a3','b1','b2','c1','Location','best')

P_rls_final = P;
Cov_theta_rls = sigma2 * P_rls_final;       % approx Cov(theta_hat)
Std_theta_rls = sqrt(diag(Cov_theta_rls));  % per-parameter std

% Final estimated parameters

disp('ARMAX (RELS) final estimate [a1 a2 a3 b1 b2 c1] = ')
disp(theta_rels_final.')
disp('Estimation Error of RLS')
disp(Std_theta_rls.')


% 4-2- One-step-ahead predicted output (ARMAX-RELS) vs real output

Yhat_RELS = zeros(sampling_num,1);
ehat_pred = zeros(sampling_num,1);   % rebuild error for prediction

for k = 4: sampling_num
    
    % use the parameter estimate available at time k-1 (causal)
    theta_km1 = theta_hist(:,k-1);
    
    phi = [ y_RELS(k-1);
            y_RELS(k-2);
            y_RELS(k-3);
            u_RELS(k-1);
            u_RELS(k-2);
            ehat_pred(k-1) ];
    
    Yhat_RELS(k) = phi.' * theta_km1;
    ehat_pred(k) = y_RELS(k) - Yhat_RELS(k);
end

figure
plot(t, y_RELS, 'LineWidth', 1.8); hold on
plot(t, Yhat_RELS, '--', 'LineWidth', 1.8);
grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('Output','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
% title('Real output vs ARMAX-RELS one-step-ahead prediction')
legend('Y (real)','Yhat (predicted)','Location','best')

%% 5- ARMAX identification using Recursive Instrumental Variables (RIV)
%%

% 5-1- Identification using RLS
% Selecting input and output
u_RIV = u_t;
y_RIV = y_t;

na = 3; nb = 2; nk = 1; nc = 1; % ARMAX orders
n_theta = na + nb + nc; % [a1 a2 a3 b1 b2 c1]

lambda = 1;

P = 1e5 * eye(n_theta);
theta = zeros(n_theta,1);
theta_hist_riv = zeros(n_theta, sampling_num);

% predicted noise-free output (instrument output)
x_hat = zeros(sampling_num,1);

% prediction error (innovation)
ehat_riv = zeros(sampling_num,1);

for k = 4:sampling_num

    % regressor built from measured data + past innovation (ARMAX)
    phi = [ y_RIV(k-1);
            y_RIV(k-2);
            y_RIV(k-3);
            u_RIV(k-1);
            u_RIV(k-2);
            ehat_riv(k-1) ];

    % instrument vector (replace y-lags with x_hat-lags)
    z = [ x_hat(k-1);
          x_hat(k-2);
          x_hat(k-3);
          u_RIV(k-1);
          u_RIV(k-2);
          ehat_riv(k-1) ];

    % RIV gain
    den = lambda + phi.' * P * z;
    K   = (P * z) / den;

    % innovation / prediction error
    eps = y_RIV(k) - phi.' * theta;

    % parameter update
    theta = theta + K * eps;

    % covariance update
    P = (P - K * phi.' * P) / lambda;

    % store
    theta_hist_riv(:,k) = theta;
    ehat_riv(k) = eps;

    % update x_hat (noise-free output estimate)
    z_pred = [ x_hat(k-1);
               x_hat(k-2);
               x_hat(k-3);
               u_RIV(k-1);
               u_RIV(k-2);
               ehat_riv(k-1) ];

    x_hat(k) = z_pred.' * theta;
end

theta_riv_final = theta;

P_riv_final = P;
Cov_theta_riv = sigma2 * P_riv_final;    
Std_theta_riv = sqrt(diag(Cov_theta_riv));

% Plot estimated parameters
figure
plot(t, theta_hist_riv.', 'LineWidth', 1.5); grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('\theta','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
% title('ARMAX-RIV Estimated Parameters')
legend('a1','a2','a3','b1','b2','c1','Location','best')

disp('ARMAX-RIV final estimate [a1 a2 a3 b1 b2 c1] = ')
disp(theta_riv_final.')
disp('Estimation Error of RIV')
disp(Std_theta_riv.')


% 5-2 One-step-ahead predicted output (ARMAX-RIV) vs real output

Yhat_RIV = zeros(sampling_num,1);
ehat_pred = zeros(sampling_num,1);

for k = 4:sampling_num
    theta_km1 = theta_hist_riv(:,k-1);

    phi = [ y_RIV(k-1);
            y_RIV(k-2);
            y_RIV(k-3);
            u_RIV(k-1);
            u_RIV(k-2);
            ehat_pred(k-1) ];

    Yhat_RIV(k) = phi.' * theta_km1;
    ehat_pred(k) = y_RIV(k) - Yhat_RIV(k);
end

figure
plot(t, y_RIV, 'LineWidth', 1.8); hold on
plot(t, Yhat_RIV, '--', 'LineWidth', 1.8);
grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('Output','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
% title('Real output vs ARMAX-RIV one-step-ahead prediction')
legend('Y (real)','Yhat (ARMAX-RIV)','Location','best')

%% 6- ARMAX estimation using Kalman Filter (KF)
%%

% Selecting input and output
u_KF = u_t;
y_KF = y_t;

na = 3; nb = 2; nk = 1; nc = 1;
n_theta = na + nb + nc; % [a1 a2 a3 b1 b2 c1]'

% KF initialization
theta = zeros(n_theta,1); % initial parameter estimate
P = 1e5 * eye(n_theta); % initial covariance

Q = 1e-8 * eye(n_theta); % process noise covariance (tracking)
R = var(e_t); % measurement noise variance

theta_hist_kf = zeros(n_theta, sampling_num);

% store innovation (prediction error) for MA part
ehat_kf = zeros(sampling_num,1);

for k = 4:sampling_num
    
    % ARMAX regressor uses past output, past input, and past innovation
    phi = [ y_KF(k-1);
            y_KF(k-2);
            y_KF(k-3);
            u_KF(k-1);
            u_KF(k-2);
            ehat_kf(k-1) ];
    
    % Predict 
    theta_bar = theta;
    P_bar = P + Q;
    
    % Update 
    S = phi.' * P_bar * phi + R; % innovation covariance
    K = (P_bar * phi) / S; % Kalman gain
    
    eps = y_KF(k) - phi.' * theta_bar;  % innovation
    theta = theta_bar + K * eps;  % parameter update
    P = (eye(n_theta) - K * phi.') * P_bar;  % covariance update
    
    % store
    theta_hist_kf(:,k) = theta;
    ehat_kf(k) = eps; % update innovation sequence
end

theta_kf_final = theta;

P_kf_final = P;
Cov_theta_kf = P_kf_final;          
Std_theta_kf = sqrt(diag(Cov_theta_kf));

% Plot parameter convergence
figure
plot(t, theta_hist_kf.', 'LineWidth', 1.5); grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('\theta','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
% title('ARMAX-KF Estimated Parameters')
legend('a1','a2','a3','b1','b2','c1','Location','best')

disp('ARMAX-KF final estimate [a1 a2 a3 b1 b2 c1] = ')
disp(theta_kf_final.')
disp('Estimation Error of KF')
disp(Std_theta_kf.')

% 6-2 One-step-ahead predicted output (ARMAX-KF) vs real output

Yhat_KF = zeros(sampling_num,1);
ehat_pred = zeros(sampling_num,1);

for k = 4:sampling_num
    theta_km1 = theta_hist_kf(:,k-1);   % causal prediction
    
    phi = [ y_KF(k-1);
            y_KF(k-2);
            y_KF(k-3);
            u_KF(k-1);
            u_KF(k-2);
            ehat_pred(k-1) ];
    
    Yhat_KF(k) = phi.' * theta_km1;
    ehat_pred(k) = y_KF(k) - Yhat_KF(k);
end

figure
plot(t, y_KF, 'LineWidth', 1.8); hold on
plot(t, Yhat_KF, '--', 'LineWidth', 1.8);
grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('Output','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
% title('Real output vs ARMAX-KF one-step-ahead prediction')
legend('Y (real)','Yhat (ARMAX-KF)','Location','best')
















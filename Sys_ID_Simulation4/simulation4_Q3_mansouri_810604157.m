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
sigma2 = var(e_t); 

% Plot step response
% figure
% plot(t, e_t,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% ylabel ('step response', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

%% 3- simulate the systems 
%%

% 3-1- Simulate the system with an unstable pole

% True ARX model parameters (na=3, nb=2, nk=1)
a1 = 1.015; % unstable pole case
a2 = -0.02;
a3 = 0.01;
b1 = 0.6;
b2 = 0.8;

% Scale PRBS input to satisfy noise-to-input ratio: var(e)/var(u) = 0.1
ratio_e_to_u = 0.1;                         
var_u_des = var(e_t) / ratio_e_to_u;        % desired input variance

u_prbs = prbs_signal * sqrt(var_u_des / var(prbs_signal));  % scaled PRBS input

% Simulate output: y(k)=a1 y(k-1)+a2 y(k-2)+a3 y(k-3)+b1 u(k-1)+b2 u(k-2)+e(k)
y_prbs_unstable = zeros(sampling_num, 1);

for k = 4:sampling_num
    y_prbs_unstable(k) = a1*y_prbs_unstable(k-1) + a2*y_prbs_unstable(k-2) + a3*y_prbs_unstable(k-3) + ...
                b1*u_prbs(k-1) + b2*u_prbs(k-2) + e_t(k);
end

% Plot simulated output for PRBS excitation
figure
plot(t, y_prbs_unstable,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)', 'Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('PRBS response', 'Fontweight','bold','fontsize',20,'fontname','Times New Roman')
grid on


% 3-2- simulate the system with non minimum phase zero

% True ARX model parameters (na=3, nb=3, nk=1)
a1 = 0.25;
a2 = -0.02;
a3 = 0.01;
b1 = 0.6;
b2 = 0.8;
b3 = 0.3;

% Scale PRBS input to satisfy noise-to-input ratio: var(e)/var(u) = 0.1
ratio_e_to_u = 0.1;                         
var_u_des = var(e_t) / ratio_e_to_u;        % desired input variance

u_prbs = prbs_signal * sqrt(var_u_des / var(prbs_signal));  % scaled PRBS input

% Simulate output: y(k)=a1 y(k-1)+a2 y(k-2)+a3 y(k-3)+b1 u(k-1)+b2 u(k-2)+e(k)
y_prbs_nmph = zeros(sampling_num, 1);

for k = 4:sampling_num
    y_prbs_nmph(k) = a1*y_prbs_nmph(k-1) + a2*y_prbs_nmph(k-2) + a3*y_prbs_nmph(k-3) + ...
                b1*u_prbs(k-1) + b2*u_prbs(k-2) + b3*u_prbs(k-3) + e_t(k);
end

% Plot simulated output for PRBS excitation
figure
plot(t, y_prbs_nmph,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)', 'Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('PRBS response', 'Fontweight','bold','fontsize',20,'fontname','Times New Roman')
grid on

%% 4- Recursive Least Squares (RLS) estimation 
%%

% 4-1- 
% Selecting input and output
U_RLS = u_prbs;
Y_RLS = y_prbs_nmph;

n_theta =6; % [a1 a2 a3 b1 b2]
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
            U_RLS(k-2);
            U_RLS(k-3)];
    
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

P_rls_final = P;
Cov_theta_rls = sigma2 * P_rls_final;       % approx Cov(theta_hat)
Std_theta_rls = sqrt(diag(Cov_theta_rls));  % per-parameter std

% Plot estimated parameters
figure
plot(t, theta_hist.', 'LineWidth', 1.5); grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('\theta','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
legend('a1','a2','a3','b1','b2', 'b3' ,'Location','best')

% Final estimated parameters
disp('RLS final estimate [a1 a2 a3 b1 b2 b3] = ')
disp(theta_rls_final.')
disp('Estimation Error of RLS')
disp(Std_theta_rls.')

% 4-2- One-step-ahead predicted output (ARMAX-RIV) vs real output

Yhat_RLS = zeros(sampling_num,1);
ehat_pred = zeros(sampling_num,1);   % rebuild error for prediction

for k = 4: sampling_num
    
    % use the parameter estimate available at time k-1 (causal)
    theta_km1 = theta_hist(:,k-1);
    
    % Regression vector for your equation 
    phi = [ Y_RLS(k-1);
            Y_RLS(k-2);
            Y_RLS(k-3);
            U_RLS(k-1);
            U_RLS(k-2);
            U_RLS(k-3)];
    
    Yhat_RLS(k) = phi.' * theta_km1;
    ehat_pred(k) = Y_RLS(k) - Yhat_RLS(k);
end

figure
plot(t, Y_RLS, 'LineWidth', 1.8); hold on
plot(t, Yhat_RLS, '--', 'LineWidth', 1.8);
grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('Output','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
% title('Real output vs ARMAX-RELS one-step-ahead prediction')
legend('Y (real)','Yhat (predicted)','Location','best')

%% 5- Closed-loop (forced feedback) for system of part 3-3 + effect on identification
%%

% We consider the "non-minimum phase" system from section 3-2 as the system of part 3-3:
a1_nm = 0.25;
a2_nm = -0.02;
a3_nm = 0.01;
b1_nm = 0.6;
b2_nm = 0.8;
b3_nm = 0.3;

% Open-loop data for the same system (already simulated in your code):
U_OL = u_prbs;           % PRBS excitation (scaled)
Y_OL = y_prbs_nmph;      % output of nmph system in open-loop

% 5-1- Close the loop with a simple controller (P controller)
%
% Forced feedback idea:
%   u(k-1) = Kp * ( r(k-1) - y(k-1) )     (causal, since plant has nk=1)
% and plant:
%   y(k) = a1*y(k-1)+a2*y(k-2)+a3*y(k-3) + b1*u(k-1)+b2*u(k-2)+b3*u(k-3) + e(k)

Kp = 0.8;               % simple proportional gain (change if needed)
r_cl = U_OL;             % reference signal (use PRBS to keep excitation "forced")
y_cl = zeros(sampling_num,1);
u_cl = zeros(sampling_num,1);

for k = 4:sampling_num
    
    % Controller computes u(k-1) from error at time (k-1)
    err_km1   = r_cl(k-1) - y_cl(k-1);
    u_cl(k-1) = Kp * err_km1;
    
    % Plant update (nmph system)
    y_cl(k) = a1_nm*y_cl(k-1) + a2_nm*y_cl(k-2) + a3_nm*y_cl(k-3) + ...
              b1_nm*u_cl(k-1) + b2_nm*u_cl(k-2) + b3_nm*u_cl(k-3) + e_t(k);
end

% last control sample (not used by plant update here, but kept for completeness)
u_cl(end) = Kp * (r_cl(end) - y_cl(end));

% Plot closed-loop signals
figure
plot(t, r_cl, 'LineWidth', 1.3); hold on
plot(t, y_cl, 'LineWidth', 1.8);
grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('Signals','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
legend('r (reference)','y_{cl} (output)','Location','best')

figure
plot(t, u_cl, 'LineWidth', 1.8); grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('u_{cl}','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
title('Closed-loop control input')

% 5-2- RLS Identification (Open-loop nmph)
n_theta_nm = 6;     % [a1 a2 a3 b1 b2 b3]
lambda_nm  = 1;     % try 0.995 if you want forgetting

P_ol = 1e5 * eye(n_theta_nm);
theta_ol = zeros(n_theta_nm,1);
theta_hist_ol = zeros(n_theta_nm, sampling_num);

for k = 4:sampling_num
    
    phi = [ Y_OL(k-1);
            Y_OL(k-2);
            Y_OL(k-3);
            U_OL(k-1);
            U_OL(k-2);
            U_OL(k-3)];
    
    den = lambda_nm + phi.' * P_ol * phi;
    K   = (P_ol * phi) / den;
    
    eps = Y_OL(k) - phi.' * theta_ol;
    theta_ol = theta_ol + K * eps;
    
    P_ol = (P_ol - K * phi.' * P_ol) / lambda_nm;
    theta_hist_ol(:,k) = theta_ol;
end

theta_ol_final = theta_ol;

% 5-3- RLS Identification (Closed-loop nmph)
U_CL = u_cl;
Y_CL = y_cl;

P_cl = 1e5 * eye(n_theta_nm);
theta_cl = zeros(n_theta_nm,1);
theta_hist_cl = zeros(n_theta_nm, sampling_num);

for k = 4:sampling_num
    
    phi = [ Y_CL(k-1);
            Y_CL(k-2);
            Y_CL(k-3);
            U_CL(k-1);
            U_CL(k-2);
            U_CL(k-3)];
    
    den = lambda_nm + phi.' * P_cl * phi;
    K   = (P_cl * phi) / den;
    
    eps = Y_CL(k) - phi.' * theta_cl;
    theta_cl = theta_cl + K * eps;
    
    P_cl = (P_cl - K * phi.' * P_cl) / lambda_nm;
    theta_hist_cl(:,k) = theta_cl;
end

theta_cl_final = theta_cl;

% 5-4- Compare parameter convergence (Open-loop vs Closed-loop)
figure
plot(t, theta_hist_ol.', 'LineWidth', 1.2); grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('\theta (Open-loop)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
legend('a1','a2','a3','b1','b2','b3','Location','best')

figure
plot(t, theta_hist_cl.', 'LineWidth', 1.2); grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('\theta (Closed-loop)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
legend('a1','a2','a3','b1','b2','b3','Location','best')

% Print final estimates + bias
theta_true_nm = [a1_nm a2_nm a3_nm b1_nm b2_nm b3_nm].';

disp('----- NMPH system (Part 3-3) True parameters [a1 a2 a3 b1 b2 b3] -----')
disp(theta_true_nm.')

disp('Open-loop RLS final estimate [a1 a2 a3 b1 b2 b3] = ')
disp(theta_ol_final.')
disp('Open-loop bias (theta_hat - theta_true) = ')
disp((theta_ol_final - theta_true_nm).')

disp('Closed-loop RLS final estimate [a1 a2 a3 b1 b2 b3] = ')
disp(theta_cl_final.')
disp('Closed-loop bias (theta_hat - theta_true) = ')
disp((theta_cl_final - theta_true_nm).')

% 5-5- One-step-ahead prediction error comparison (Open-loop vs Closed-loop)
% Open-loop prediction
Yhat_OL = zeros(sampling_num,1);
for k = 4:sampling_num
    theta_km1 = theta_hist_ol(:,k-1);
    phi = [ Y_OL(k-1);
            Y_OL(k-2);
            Y_OL(k-3);
            U_OL(k-1);
            U_OL(k-2);
            U_OL(k-3)];
    Yhat_OL(k) = phi.' * theta_km1;
end
rmse_OL = sqrt(mean((Y_OL(4:end) - Yhat_OL(4:end)).^2));

figure
plot(t, Y_OL, 'LineWidth', 1.8); hold on
plot(t, Yhat_OL, '--', 'LineWidth', 1.8);
grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('Output','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
legend('Y_{OL} (real)','Yhat_{OL} (pred)','Location','best')
title(['Open-loop one-step prediction | RMSE = ' num2str(rmse_OL)])

% Closed-loop prediction
Yhat_CL = zeros(sampling_num,1);
for k = 4:sampling_num
    theta_km1 = theta_hist_cl(:,k-1);
    phi = [ Y_CL(k-1);
            Y_CL(k-2);
            Y_CL(k-3);
            U_CL(k-1);
            U_CL(k-2);
            U_CL(k-3)];
    Yhat_CL(k) = phi.' * theta_km1;
end
rmse_CL = sqrt(mean((Y_CL(4:end) - Yhat_CL(4:end)).^2));

figure
plot(t, Y_CL, 'LineWidth', 1.8); hold on
plot(t, Yhat_CL, '--', 'LineWidth', 1.8);
grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
ylabel('Output','Fontweight','bold','fontsize',20,'fontname','Times New Roman')
legend('Y_{CL} (real)','Yhat_{CL} (pred)','Location','best')

disp('----- Prediction error comparison (lower is better) -----')
disp(['RMSE Open-loop  = ' num2str(rmse_OL)])
disp(['RMSE Closed-loop = ' num2str(rmse_CL)])




clc 
clear 
close all

%% 
% Implementation for System Identification Course - Simulation 2, Task 1
%
% Author: [M.M.Mansouri] | Date: [2025-12-25] 
% Email: [mmhdimansouri@gmail.com]

%% 1- Parameters
%%

% Experiment specifications such as sampling time, duration, and other relevant parameters.
Experiment_specifications;

% Override some of the parameters
sampling_num = 5000;                 % Number of samples 
sampling_time = 0.1;               % Sampling time [seconds]
sampling_rate = 1 / sampling_time;  % Sampling frequency [Hz]
duration = sampling_num / sampling_rate; % Duration of the signal [seconds]
noise_power = 0.00001; 
u_power = 0.007;
k = (0:sampling_num-1)';

% Student ID remainder (mod 5) = 2, so the following parameter set is used.
R0 = 92e-3;  % [Ohm]
R1 = 4e-3;   % [Ohm]
R2 = 22e-3;  % [Ohm]
c1 = 910;    % [F]
c2 = 1200;   % [F]

% SOC Parameters 
alpha = 1;
C = 4.5;

% Model constants (discrete-time coefficients)
alpha1 = (2 * R1 * c1)/sampling_time;
alpha2 = (2 * R2 * c2)/sampling_time;

theta1 = -( R0*(1 + alpha1)*(1 + alpha2) + R1*(1 + alpha2) + R2*(1 + alpha1) );
theta2 = -( 2*R0*(1 - alpha1*alpha2) + R1*(1 - alpha2) + R2*(1 - alpha1) );
theta3 = -( R0*(1 - alpha1)*(1 - alpha2) + R1*(1 - alpha2) + R2*(1 - alpha1) );
theta4 = ( (1 - alpha1)*(1 + alpha2) + (1 - alpha2)*(1 + alpha1) ) / ( (1 + alpha1)*(1 + alpha2) );
theta5 = -( (1 - alpha1)*(1 - alpha2) ) / ( (1 + alpha1)*(1 + alpha2) );

theta_true = [theta1 theta2 theta3 theta4 theta5];    

%% 2- Generate input data u_i(t) 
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

% Single cosine input
I1_t = cos(0.2 * pi * t);  

 % Two-tone cosine
I2_t = cos(0.2 * pi * t) + 0.5 * cos(0.3 * pi * t);

% Step + multi-cosine input (sum of two cosine signals and step)
I3_t = 1 + cos(0.2 * pi * t) + 0.5 * cos(0.3 * pi * t) + 0.5 * cos(pi * t);

% White-noise input
I4_t = data_white_noise.u(:, 1);

% Plot input signals
figure
plot(t, I4_t,'Linewidth',0.2); hold on
plot(t, I1_t,'Linewidth',3);   hold on
plot(t, I2_t,'Linewidth',3);   hold on
plot(t, I3_t,'Linewidth',3);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('input signals u_i(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('White-noise input', 'Step + multi-cosine', 'Two-tone cosine', 'Step + multi-cosine')
axis([0 100 -1.5 3.5])

%% 3- Compute U_ocv
%%

% 3-1- Compute SOC for each current excitation signal
SOC = ones(4, sampling_num);

for i = 2: sampling_num
    SOC(1, i) = SOC(1, i - 1) - sampling_time/(3600*C) * I1_t(i - 1);
    SOC(2, i) = SOC(2, i - 1) - sampling_time/(3600*C) * I2_t(i - 1);
    SOC(3, i) = SOC(3, i - 1) - sampling_time/(3600*C) * I3_t(i - 1);
    SOC(4, i) = SOC(4, i - 1) - sampling_time/(3600*C) * I4_t(i - 1);
end

% Saturate SOC to the physical bounds [0, 1]
SOC = min(max(SOC, 0), 1);

% 3-2- Compute open-circuit voltage for each SOC trajectory
U_ocv = ocv_poly(SOC);

%% 4- ARX model: output y(k) and terminal voltage U_t(k)
%%

U_t = zeros(4, sampling_num);
y  = zeros(4, sampling_num);

% Stack inputs as rows (each row corresponds to one excitation signal)
I = [I1_t.'; I2_t.'; I3_t.'; I4_t.'];

for i = 1:4
    for j = 3: sampling_num
        y(i, j) = theta4 * y(i, j-1) + theta5 * y(i, j-2) + theta1 * I(i, j) ...
                + theta2 * I(i, j-1) + theta3 * I(i, j-2) + e_t(j);

        U_t(i, j) = U_ocv(i, j) - y(i, j);
    end
end

y_labels = { 'terminal voltage – Case 1: cos(0.2\pi t)', ...
             'terminal voltage – Case 2: Multi-sinusoidal', ...
             'terminal voltage – Case 3: DC + Multi-sinusoidal', ...
             'terminal voltage – Case 4: White noise input'};

for i = 1:4
    figure
    plot(t, U_t(i,:), 'LineWidth', 1)
    set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
    xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
    ylabel(y_labels{i})
    grid on
end

%% 5- Identification using Least Squares (LS) method
%%
% Reset for each case separately
theta_hat_LS = zeros(4, 5);  % 4 cases, 5 parameters

for i = 1:4
    % Reset for each case
    Phi = [];
    Y = [];
    
    % Build regression matrix for this case only
    for j = 3: sampling_num  
        Phi = [Phi; [I(i, j) I(i, j-1) I(i, j-2) y(i, j-1) y(i, j-2)]];
        Y = [Y; y(i, j)];
    end
    
    % LS estimate
    theta_hat_LS(i,:) = ((Phi'*Phi)\(Phi'*Y)).'; 
end

%% 6- Reconstruct Physical Parameters from Estimated Theta
%%

% Initialize arrays to store reconstructed parameters
R0_est = zeros(4,1);
R1_est = zeros(4,1);
R2_est = zeros(4,1);
C1_est = zeros(4,1);
C2_est = zeros(4,1);

% For each case, solve for parameters
for i = 1:4
    % Get estimated theta for this case
    th = theta_hat_LS(i,:);
    
    % Solve for a1 and a2 first using theta4 and theta5 equations
    syms a1 a2
    eq1 = ((1-a1)*(1+a2) + (1-a2)*(1+a1)) / ((1+a1)*(1+a2)) == th(4);
    eq2 = -((1-a1)*(1-a2)) / ((1+a1)*(1+a2)) == th(5);
    
    % Solve for a1 and a2 - get all solutions
    sol = vpasolve([eq1, eq2], [a1, a2]);
    
    % Convert to arrays
    a1_vals = double(sol.a1);
    a2_vals = double(sol.a2);
    
    % Always choose Solution 2 (second solution)
    if length(a1_vals) >= 2
        alpha1_est = a1_vals(2);
        alpha2_est = a2_vals(2);
    else
        % If only one solution, use it
        alpha1_est = a1_vals(1);
        alpha2_est = a2_vals(1);
    end
    
    % Now solve for R0, R1, R2 using theta1, theta2, theta3
    syms R0_sym R1_sym R2_sym
    
    % Equations from theta1, theta2, theta3
    eq1_sym = -(R0_sym*(1 + alpha1_est)*(1 + alpha2_est) + ...
                R1_sym*(1 + alpha2_est) + R2_sym*(1 + alpha1_est)) == th(1);
    eq2_sym = -(2*R0_sym*(1 - alpha1_est*alpha2_est) + ...
                R1_sym*(1 - alpha2_est) + R2_sym*(1 - alpha1_est)) == th(2);
    eq3_sym = -(R0_sym*(1 - alpha1_est)*(1 - alpha2_est) + ...
                R1_sym*(1 - alpha2_est) + R2_sym*(1 - alpha1_est)) == th(3);
    
    % Solve the linear system
    sol_R = vpasolve([eq1_sym, eq2_sym, eq3_sym], [R0_sym, R1_sym, R2_sym]);
    
    % Extract solutions
    R0_est(i) = double(sol_R.R0_sym);
    R1_est(i) = double(sol_R.R1_sym);
    R2_est(i) = double(sol_R.R2_sym);
    
    % Calculate C1 and C2 from alpha1 and alpha2
    C1_est(i) = alpha1_est * sampling_time / (2 * R1_est(i));
    C2_est(i) = alpha2_est * sampling_time / (2 * R2_est(i));
end

% Print true vs reconstructed physical parameters (from LS-theta)
fprintf('Physical parameter reconstruction (True vs Estimated)\n');

fprintf('True:  R0 = %.6e  R1 = %.6e  R2 = %.6e  C1 = %.6e  C2 = %.6e\n', ...
        R0, R1, R2, c1, c2);

Case_com = { 'Case 1: cos(0.2\\pi t)', ...
             'Case 2: Multi-sinusoidal', ...
             'Case 3: DC + Multi-sinusoidal', ...
             'Case 4: White noise input'};

for i = 1:4
    fprintf('\n%s\n', Case_com{i});
    fprintf('Est :  R0 = %.6e  R1 = %.6e  R2 = %.6e  C1 = %.6e  C2 = %.6e\n', ...
            R0_est(i), R1_est(i), R2_est(i), C1_est(i), C2_est(i));
    fprintf('Err :  dR0= %.3e  dR1= %.3e  dR2= %.3e  dC1= %.3e  dC2= %.3e\n', ...
            R0_est(i)-R0, R1_est(i)-R1, R2_est(i)-R2, C1_est(i)-c1, C2_est(i)-c2);
end

%% 7- Identification using Weighted Least Squares (WLS) method
%%

% Initialize for WLS
theta_hat_WLS = zeros(4, 5);  % 4 cases, 5 parameters

for i = 1:4
    % Reset for each case
    Phi = [];
    Y = [];
    
    % Build regression matrix for this case only
    for j = 3: sampling_num
        Phi = [Phi; [I(i, j) I(i, j-1) I(i, j-2) y(i, j-1) y(i, j-2)]];
        Y = [Y; y(i, j)];
    end
    
    % Number of samples
    reg_size = size(Phi, 1);
    
    % Create weighting matrix W (similar to your example)
    W = zeros(reg_size, reg_size);
    for j = 1: reg_size
        if j < reg_size/2
            W(j,j) = 0.1;  % Lower weight for first 50 samples
        else
            W(j,j) = 1;    % Full weight for rest
        end
    end
    
    % WLS estimation: θ = (Φ'WΦ)^{-1}Φ'Wy
    theta_hat_WLS(i,:) = (Phi' * W * Phi) \ (Phi' * W * Y);
    
end


%% 8- Identification using Generalized Least Squares (GLS) method
%%
% GLS (iterative): start from LS theta, compute residuals r = Y - Phi*theta 
% and fit an AR(2) model r(k) = -f1 r(k-1) - f2 r(k-2) + w(k).
% Apply the corresponding filter F(q^-1)=1+f1 q^-1+f2 q^-2 to both Y and Phi 
% to reduce noise correlation (whiten the regression).
% Re-estimate theta by LS on the filtered data and repeat until theta converges.

theta_hat_GLS = zeros(4, 5);   % 4 cases, 5 parameters
F_hat_GLS     = zeros(4, 2);   % AR(2) noise coefficients per case

tol_gls  = 1e-6;
max_iter = 1000;

for i = 1:4
    
    % Initialize GLS with the LS estimate for this case
    theta_it = theta_hat_LS(i,:).';
    
    % Case data
    ui = I(i,:).';
    yi = y(i,:).';
    
    % Build the ARX regression once: Y = Phi*theta + r, for k = 3..N
    Phi = [];
    Y   = [];
    for k_idx = 3:sampling_num
        Phi = [Phi; ui(k_idx) ui(k_idx-1) ui(k_idx-2) yi(k_idx-1) yi(k_idx-2)];
        Y   = [Y;   yi(k_idx)];
    end
    
    n_samples = size(Phi,1); % = sampling_num - 2
    
    % Variables for convergence check
    theta_prev = theta_it + 10*tol_gls;
    % Default AR(2) coefficients
    f_hat = [0; 0];
    
    iter = 0;
    while (norm(theta_it - theta_prev, inf) > tol_gls) && (iter < max_iter)
        iter = iter + 1;
        theta_prev = theta_it;
        
        % Residuals (prediction error) using current theta
        residuals = Y - Phi * theta_it;    
        
        % Estimate AR(2) noise model on residuals:
        %  residuals(k) = -f1*residuals(k-1) - f2*residuals(k-2) + w(k)
        PhiF = [-residuals(2:end-1), -residuals(1:end-2)];
        YF   =  residuals(3:end);
        f_hat = PhiF \ YF; % [f1; f2]
        
        f1h = f_hat(1);
        f2h = f_hat(2);
        
        % Apply the whitening filter F(q^-1)=1+f1 q^-1+f2 q^-2 to the regression:
        %    Y_tilde   = F(q^-1)Y
        %    Phi_tilde = F(q^-1)Phi
        Y_thilda   = Y;
        Phi_thilda = Phi;
        
        % Handle the first available filtered row
        if n_samples >= 2
            Y_thilda(2)      = Y(2)      + f1h * Y(1);
            Phi_thilda(2,:)  = Phi(2,:)  + f1h * Phi(1,:);
        end
        
        % Filter remaining rows
        for r = 3:n_samples
            Y_thilda(r)     = Y(r)     + f1h*Y(r-1)     + f2h*Y(r-2);
            Phi_thilda(r,:) = Phi(r,:) + f1h*Phi(r-1,:) + f2h*Phi(r-2,:);
        end
        
        %  Store final GLS estimate and estimated noise model coefficients
        theta_it = Phi_thilda \ Y_thilda;     % 5x1
        
    end
    
    theta_hat_GLS(i,:) = theta_it.';
    F_hat_GLS(i,:)     = f_hat.';
end

%% 9- Identification using BLUE method
%%
% Identification using BLUE method (conventional)
% Assumption: the regression disturbance v(k) is colored and follows
%   v(z) = 1/(1 + f1 z^-1) * e(z)   with e(k) white, Var(e)=lambda^2.
% Then R = E{v v^T} = lambda^2 * G*G' (where v = G e), and BLUE is computed by
%   theta_BLUE = (Phi' R^{-1} Phi)^{-1} Phi' R^{-1} Y.

f1 = 0.5;

% Generate colored disturbance v(k) from white noise e(k) using:
%   v(z) = 1/(1 + f1 z^-1) * e(z)  <=>  v(k) = e(k) - f1*v(k-1),  v(0)=0
v_t = zeros(sampling_num,1);
v_t(1) = e_t(1);  % v(0)=0 assumption
for k = 2: sampling_num
    v_t(k) = e_t(k) - f1*v_t(k-1);
end

U_t1 = zeros(4, sampling_num);
y1 = zeros(4, sampling_num);

% Simulate ARX output y1(k) for each excitation case and add v(k) as the output disturbance
for i = 1:4
    for j = 3: sampling_num
        y1(i, j) = theta4 * y1(i, j-1) + theta5 * y1(i, j-2) + theta1 * I(i, j) ...
                + theta2 * I(i, j-1) + theta3 * I(i, j-2) + v_t(j);

        U_t1(i, j) = U_ocv(i, j) - y1(i, j);
    end
end

theta_hat_BLUE = zeros(4,5);

for i = 1:4
    
    % For this case
    yi = y1(i,:).'; 
    ui = I(i,:).';    
    
     % Build regression Y = Phi*theta + v for k = 3..N
    idx = 3:sampling_num;
    Y   = yi(idx); 
    
    Phi = [ui(idx) ui(idx-1) ui(idx-2) yi(idx-1) yi(idx-2) ]; 
    
    n_samples = length(Y); 
    
    % Build covariance matrix R for v over these n_samples points
    % v(k) = e(k) - f1*v(k-1), v(0)=0  => v = G e
    h = (-f1).^(0:n_samples-1)';            
    G = tril(toeplitz(h, [h(1) zeros(1,n_samples-1)]));  
    
    R = u_power * (G * G.');
    R = (R + R.')/2; % enforce SPD
    
    % BLUE estimate: theta = (Phi' R^{-1} Phi)^{-1} Phi' R^{-1} Y
    theta_hat_BLUE(i,:) = ((Phi' * (R \ Phi)) \ (Phi' * (R \ Y))).';
end

%% 10- Estimation error comparison: LS / WLS / GLS / BLUE (per input case)
%%

ThetaTrue  = repmat(theta_true, 4, 1);                  % 4x5 (one row per case)

% Parameter errors (estimated - true)
err_LS   = theta_hat_LS   - ThetaTrue;
err_WLS  = theta_hat_WLS  - ThetaTrue;
err_GLS  = theta_hat_GLS  - ThetaTrue;
err_BLUE = theta_hat_BLUE - ThetaTrue;

% RMSE of parameter vector per case (one number per input signal)
rmse_LS   = sqrt(mean(err_LS.^2,   2));
rmse_WLS  = sqrt(mean(err_WLS.^2,  2));
rmse_GLS  = sqrt(mean(err_GLS.^2,  2));
rmse_BLUE = sqrt(mean(err_BLUE.^2, 2));

% Display numerical comparison + estimated parameters for each case

Case_com = { 'Case 1: cos(0.2\pi t)', ...
             'Case 2: Multi-sinusoidal', ...
             'Case 3: DC + Multi-sinusoidal', ...
             'Case 4: White noise input'};

for i = 1:4
    fprintf('\n====================================\n');
    fprintf('%s\n', Case_com{i});
    fprintf('True theta  : [%.6e  %.6e  %.6e  %.6e  %.6e]\n', theta_true);

    fprintf('LS   theta  : [%.6e  %.6e  %.6e  %.6e  %.6e]\n', theta_hat_LS(i,:));
    fprintf('WLS  theta  : [%.6e  %.6e  %.6e  %.6e  %.6e]\n', theta_hat_WLS(i,:));
    fprintf('GLS  theta  : [%.6e  %.6e  %.6e  %.6e  %.6e]\n', theta_hat_GLS(i,:));
    fprintf('BLUE theta  : [%.6e  %.6e  %.6e  %.6e  %.6e]\n', theta_hat_BLUE(i,:));

    fprintf('RMSE(LS)    = %.6e\n', rmse_LS(i));
    fprintf('RMSE(WLS)   = %.6e\n', rmse_WLS(i));
    fprintf('RMSE(GLS)   = %.6e\n', rmse_GLS(i));
    fprintf('RMSE(BLUE)  = %.6e\n', rmse_BLUE(i));

    % Determine and print best algorithm (minimum RMSE) for this case
    rmse_vec = [rmse_LS(i) rmse_WLS(i) rmse_GLS(i) rmse_BLUE(i)];
    method_names = {'LS','WLS','GLS','BLUE'};
    [rmse_best, idx_best] = min(rmse_vec);
    
    fprintf('Best algorithm for this case is %s (RMSE = %.6e)\n', method_names{idx_best}, rmse_best);
end



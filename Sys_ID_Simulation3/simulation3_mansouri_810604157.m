clc 
clear 
close all

%% 
% Implementation for System Identification Course - Simulation 3
%
% Author: [M.M.Mansouri] | Date: [2026-02-06] 
% Email: [mmhdimansouri@gmail.com]

%% 1-1- state space modeling
%% 

% Experiment specifications such as sampling time, duration, and other relevant parameters.
Experiment_specifications;

% Model parameters
m = 1.0; % mass [kg]
k = 100.0; % stiffness [N/m]
b = 2.0; % viscous damping [N*s/m]

m1 = m;  m2 = m;
k1 = k;  k2 = k;
b1 = b;  b2 = b;

% Continuous-time state-space matrices (x = [x1; x1dot; x2; x2dot])
A = [ 0        1         0        0;
     -k1/m1   -b1/m1     k1/m1     b1/m1;
      0        0         0        1;
      k1/m2    b1/m2   -(k1+k2)/m2 -(b1+b2)/m2 ];

B = [0; 1/m1; 0; 0];

% Output: y = x1 + x2
C = [1 0 1 0];
D = 0;

% Create continuous-time state-space model
sys = ss(A,B,C,D);

%% 1-2- Sampling time selection and discretization 
%%

% A sensible sampling time should be fast enough to capture the highest
% oscillation frequency of the system. A common rule is:
% Use at least 20 samples per period of the fastest mode.

% Estimate dominant (damped) modal frequencies from continuous-time poles
poles_sys = eig(A); % continuous-time poles
w_d = abs(imag(poles_sys));  % damped rad/s (imag parts)
w_max = max(w_d); % fastest oscillation [rad/s]
f_max = w_max/(2*pi); % fastest oscillation [Hz]

% Recommended sampling time (>= 20 samples per fastest period)
Ts_rec = 1/(20*f_max);

% Choose a convenient sampling time smaller than the recommendation
Ts = 0.01;  % [s] (100 Hz sampling)

% Quick check (optional)
fprintf('Fastest mode: %.3f Hz  |  Ts_rec <= %.4f s  |  Chosen Ts = %.4f s\n', ...
        f_max, Ts_rec, Ts);

% Discretize using Zero-Order Hold
sysd = c2d(sys, Ts, 'zoh');

% Extract discrete-time matrices if needed
[Ad, Bd, Cd, Dd] = ssdata(sysd);

%% 1-3- Generate input data u_i(t) and noise e(t)
%%

% Override some of the parameters
sampling_num = 5000;                 % Number of samples 
sampling_time = Ts;               % Sampling time [seconds]
sampling_rate = 1 / sampling_time;  % Sampling frequency [Hz]
duration = sampling_num / sampling_rate; % Duration of the signal [seconds]
noise_power = 0.001;

t = ((0:sampling_num-1) * sampling_time).'; % Time vector 
index = (0:sampling_num-1)'; % index vector

% 1-3-1- Step input
step_signal = ones(size(t));  

% Plot Step input
% figure
% plot(t, step_signal,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
% ylabel ('step signal', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

% 1-3-2- PRBS input 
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

% 1-3-3- Band-limited chirp input
% The chirp frequency is limited below Nyquist (Fs/2) to avoid aliasing.
% Choose a frequency range that is informative for the system dynamics.

f0 = 0.2;                               % Start frequency [Hz]
f1 = min(6.0, 0.4*(sampling_rate/2));   % End frequency [Hz] (safe margin)
chirp_signal = chirp(t, f0, t(end), f1, 'linear');

% Plot Chirp input
% figure
% plot(t, chirp_signal,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
% ylabel ('chirp signal', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% axis([0 5 -1 1])

% 1-3-4- Generate the noise e(t)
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

%% 1-4- Simulate The system
%%
% To simulate the output, we use the simulate_ARX function, which maps the
% input u(t) and noise e(t) to the output y(t).

noise_ratio = 0.2;

% 1-4-1- Step response
y_step = lsim(sysd, step_signal, t);
y_step_white = y_step + e_t * (noise_ratio * std (y_step) / std(e_t));

% Plot step response
% figure
% plot(t, y_step_white,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% ylabel ('step response', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% axis([0 15 0 0.06])
% grid on

% 1-4-2- PRBS response
y_PRBS = lsim(sysd, prbs_signal, t);
y_PRBS_white = y_PRBS + e_t * (noise_ratio * std (y_PRBS) / std(e_t));

% Plot PRBS response
% figure
% plot(t, y_PRBS_white,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% ylabel ('PRBS response', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% axis([0 15 -0.1 0.1])
% grid on

% 1-4-3- Chirp response
y_Chirp = lsim(sysd, chirp_signal, t);
y_Chirp_white = y_Chirp + e_t * (noise_ratio * std (y_Chirp) / std(e_t));

% Plot Chirp response
% figure
% plot(t, y_Chirp_white,'Linewidth',2);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% ylabel ('Chirp response', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% axis([0 25 -0.2 0.2])
% grid on

% 1-4-4- Build identification datasets (iddata objects)
data_step  = iddata(y_step_white,  step_signal,  sampling_time);
data_prbs  = iddata(y_PRBS_white,  prbs_signal,  sampling_time);
data_chirp = iddata(y_Chirp_white, chirp_signal, sampling_time);

%% 5- Input Power Spectral Density (PSD) of the inputs
%%
% We estimate the input PSD via:
% 1) biased auto-correlation r_uu(k) = E{u(n)u(n-k)}
% 2) Fourier transform of r_uu(k)  ->  Phi_u(ω)

% 1-5-1- Cross-Correlation and Auto-Correlation for step input
[r_uu_step, ~] = xcorr(step_signal, sampling_num, 'biased');
% FFT of correlations → spectral density estimate
Phi_u_step  = fftshift(fft(r_uu_step));    % Φ_u(ω)

omega = linspace(-pi, pi, length(r_uu_step)); 

% Plot |Φ_u(ω)|
% figure
% plot(omega, abs(Phi_u_step), 'LineWidth', 2);
% set(gca, 'FontSize', 20, 'FontName', 'Times New Roman')
% xlabel('\omega (rad/s)', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')
% ylabel('|\Phi_u(\omega)|- Step siganl',    'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')
% grid on

% 1-5-2- Cross-Correlation and Auto-Correlation for PRBS input
[r_uu_prbs, ~] = xcorr(prbs_signal, sampling_num, 'biased');
Phi_u_prbs = fftshift(fft(r_uu_prbs));    % Φ_u(ω)

% Plot |Φ_u(ω)|
% figure
% plot(omega, abs(Phi_u_prbs), 'LineWidth', 2);
% set(gca, 'FontSize', 20, 'FontName', 'Times New Roman')
% xlabel('\omega (rad/s)', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')
% ylabel('|\Phi_u(\omega)|- PRBS siganl',    'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')
% grid on

% 1-5-3- Cross-Correlation and Auto-Correlation for chirp input
[r_uu_chrip, ~] = xcorr(chirp_signal, sampling_num, 'biased');
Phi_u_chrip = fftshift(fft(r_uu_chrip));    % Φ_u(ω)

% Plot |Φ_u(ω)|
% figure
% plot(omega, abs(Phi_u_chrip), 'LineWidth', 2);
% set(gca, 'FontSize', 20, 'FontName', 'Times New Roman')
% xlabel('\omega (rad/s)', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')
% ylabel('|\Phi_u(\omega)|- Chrip siganl',    'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman')
% grid on

%% 1-6- Low-pass filtering on noisy output
%% 

% Apply a low-pass filter to the noisy output and visualize its effect.
% Dataset: PRBS experiment
y_true_6_1 = y_PRBS; % noise-free output from true model
y_noisy_6_1 = y_PRBS_white;   % noisy measured output

% Design a low-pass filter
fc = 1; % cutoff frequency [Hz]
Wn = fc/(sampling_rate/2);  

% 4th-order Butterworth low-pass filter
[bb, aa] = butter(4, Wn, 'low');

% Zero-phase filtering 
y_filt = filtfilt(bb, aa, y_noisy_6_1);

% Plot true vs noisy vs filtered ----
figure
plot(t, y_true_6_1, 'r', 'LineWidth', 3); hold on
plot(t, y_noisy_6_1, 'b', 'LineWidth', 1.2)
plot(t, y_filt, 'k', 'LineWidth', 3)
grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
ylabel('Output y(t)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('True (noise-free)','Measured (noisy)','Low-pass filtered')
axis([0 5 -0.08 0.06])

%% 2-1- State-Space Identification via Predictive Error Method 
%% 

% Using PRBS dataset selected earlier
orders = [2 3 4 5];              % model orders to test
models = cell(numel(orders),1);  % store estimated models

% ssest options (PEM)
opt = ssestOptions;
opt.InitialState = 'estimate';
opt.Focus = 'prediction';
opt.Display = 'off';

% Estimate one discrete-time state-space model for each candidate order
for i = 1:numel(orders)
    nx = orders(i);
    models{i} = ssest(data_prbs, nx, opt);
    fprintf('Estimated ss model with order nx = %d\n', nx);
end

%% 2-2- Select the final model order for PEM
%% 

data_val = data_chirp;          % use chirp as validation dataset

nO = numel(models);
fit_val = zeros(nO,1);

% Compute validation fit (%) for each candidate model
for i = 1:nO
    [~, fit_val(i)] = compare(data_val, models{i});   % <-- cell indexing
    fprintf('Validation fit for nx = %d : %.2f %%\n', orders(i), abs(fit_val(i)));
end

% Plot fit vs order
figure
plot(orders, abs(fit_val), '-o', 'LineWidth', 2);
grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('Model order n_x', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
ylabel('Validation fit (%)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

% Pick the simplest model within a small margin of the best fit
bestFit = max(fit_val);
margin  = 1.0;   % [%]

idxCand  = find(fit_val >= (bestFit - margin));
idxFinal = idxCand(1);  % smallest order among good candidates

sys_final = models{idxFinal};   % cell indexing
data_pred = predict(sys_final, data_val, 1);   % k = 1 step
nx_final  = orders(idxFinal);

fprintf('Selected final order: nx = %d (fit = %.2f%%, best = %.2f%%)\n', ...
        nx_final, fit_val(idxFinal), bestFit);

% Plot measured vs predicted
figure
plot(t, data_val.y, 'LineWidth', 1.2); hold on
plot(t, data_pred.y,  'LineWidth', 2);
grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
ylabel('y(t)',   'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
legend('Measured output','Predicted output (1-step ahead)')

% Residual analysis checks
figure
resid(data_val, sys_final);
set(gca, 'fontsize',14 ,'fontname' ,'Times New Roman')

%% 3-1- ARX vs IV4 under aggressive COLORED measurement noise
%%

% Create colored measurement noise by filtering a white-noise sequence e_t
% using an AR(1) model. Larger rho (closer to 1) produces stronger
rho = 0.5;
v = filter(1, [1 -rho], e_t);      % AR(1) colored noise sequence

% Scale the colored noise relative to the signal level 
noise_ratio_colored = 0.20;
v = v * (noise_ratio_colored*std(y_PRBS) / std(v));

% Noisy PRBS output used for identification
y_prbs_meas = y_PRBS + v;

% Identification dataset (noisy output, clean input)
data_prbs_noisy = iddata(y_prbs_meas, prbs_signal, Ts);
data_prbs_noisy = detrend(data_prbs_noisy, 0);  % remove mean only

% remove a short transient
n0 = 20;
data_prbs_noisy = data_prbs_noisy(n0+1:end);

% Validation dataset, chirp input
y_val_Chrip = y_Chirp + v;
data_val_Chrip = iddata(y_val_Chrip, chirp_signal, Ts);
data_val_Chrip = detrend(data_val_Chrip, 0);
data_val_Chrip = data_val_Chrip(n0+1:end);

%% 3-2- rid search for the best ARX and IV4 model orders 
%%

% We search over candidate ARX orders (na, nb) with a fixed input delay nk.
% The best order is selected as the one that maximizes the validation fit (%) on data_val_true.

% ARX (LS/PEM) order 
nk_list = 1;                 % input delay in samples (nk=1 is typical for strictly proper discrete models)
na_list = 2:30;              % candidate output polynomial orders
nb_list = 2:30;              % candidate input polynomial orders

bestFit_arx = -Inf;          % best validation fit found so far
bestNN_arx  = [4 4 nk_list]; % corresponding best [na nb nk]

for na = na_list
    for nb = nb_list
        nn = [na nb nk_list];

        % Estimate ARX model 
        m_arx = arx(data_prbs_noisy, nn);

        % Evaluate model quality on validation data
        [~, fit_tmp] = compare(data_val_Chrip, m_arx);

        % Keep the best-performing order
        if fit_tmp > bestFit_arx
            bestFit_arx = fit_tmp;
            bestNN_arx  = nn;
        end
    end
end

fprintf('Best ARX order: na=%d, nb=%d, nk=%d (fit=%.2f%%)\n', ...
        bestNN_arx(1), bestNN_arx(2), bestNN_arx(3), bestFit_arx);

% IV4 order
nk_list_iv = 1;                  % input delay in samples
na_list_iv = 2:20;               % candidate output polynomial orders (restricted)
nb_list_iv = 2:20;               % candidate input polynomial orders (restricted)


bestFit_iv = -Inf;               % best validation fit found so far
bestNN_iv  = [4 4 nk_list_iv];   % corresponding best [na nb nk]

for na = na_list_iv
    for nb = nb_list_iv
        nn = [na nb nk_list_iv];

        % Estimate ARX structure using instrumental variables (reduces bias under colored noise)
        m_iv = iv4(data_prbs_noisy, nn);

        % Evaluate model quality on validation data (fit in percent)
        [~, fit_tmp] = compare(data_val_Chrip, m_iv);

        % Keep the best-performing order
        if fit_tmp > bestFit_iv
            bestFit_iv = fit_tmp;
            bestNN_iv  = nn;
        end
    end
end

fprintf('Best IV4 order: na=%d, nb=%d, nk=%d (fit=%.2f%%)\n', ...
        bestNN_iv(1), bestNN_iv(2), bestNN_iv(3), bestFit_iv);

%% 3-3- Estimate the final ARX and IV4 models using the selected best orders
%%

% Re-estimate the models using the best (na, nb, nk) found in the grid search.
% ARX: least-squares/PEM estimate
sys_arx = arx(data_prbs_noisy, bestNN_arx);

% IV4: instrumental variable estimate (typically less biased under colored noise)
sys_iv  = iv4(data_prbs_noisy, bestNN_iv);


%% 3-4- Compare on the noise-free validation dataset 
%%

% 3-4-1- Time-domain output comparison (validation dataset)
% Compare measured (validation) output against model-predicted output.
% First compare ARX vs IV4, then include the Q2 PEM state-space model.
figure
compare(data_val_Chrip, sys_arx, sys_iv);
grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
legend('True output','ARX (LS/PEM)','IV (iv4)')

figure
compare(data_val_Chrip, sys_arx, sys_iv, sys_final);
grid on
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
legend('True output','ARX (LS/PEM)','IV (iv4)','PEM SS (Q2)')

% 3-4-2- Pole locations (do the dominant modes shift?)
% Compare pole locations of the identified ARX and IV4 models.
% Large shifts in dominant poles may indicate bias or overfitting.
p_arx = pole(sys_arx);
p_iv  = pole(sys_iv);

disp('Poles of ARX (LS/PEM):'); disp(p_arx);
disp('Poles of IV4:');         disp(p_iv);

% Pole-zero maps in the z-plane
% ARX zeros/poles (numeric)
z_arx = zero(sys_arx);  p_arx = pole(sys_arx);
if iscell(z_arx), z_arx = z_arx{1}; end
if iscell(p_arx), p_arx = p_arx{1}; end

figure
zplane(z_arx(:), p_arx(:));
title('ARX: Zeros and Poles')

% IV4 zeros/poles (numeric)
z_iv = zero(sys_iv);    p_iv = pole(sys_iv);
if iscell(z_iv), z_iv = z_iv{1}; end
if iscell(p_iv), p_iv = p_iv{1}; end

figure
zplane(z_iv(:), p_iv(:));
title('IV4: Zeros and Poles')


% 3-4-3- Residual analysis 
% Residual tests verify whether the remaining prediction error behaves like noise:
% - autocorrelation close to zero (whiteness)
% - cross-correlation with input close to zero (independence)

figure
resid(data_prbs_noisy, sys_arx);
set(gca, 'fontsize',14 ,'fontname' ,'Times New Roman')
title('arx Estimation')

figure
resid(data_prbs_noisy, sys_iv);
set(gca, 'fontsize',14 ,'fontname' ,'Times New Roman')
title('IV Estimation')



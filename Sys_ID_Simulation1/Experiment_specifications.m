
%%
% This code serves as the configuration setup, setting all the required hyperparameters.

% Author: [M.M.Mansouri] | Date: ['2024-06-1']
% Email:[mmhdimansouri@gmail.com]

%% Experiment specifications
%%

sampling_num = 500; % the number of samples 

sampling_time = 0.02; % sampling time [seconds]

sampling_rate = 1 / sampling_time; % sampling frequency [Hz]

duration =  sampling_num/ sampling_rate; % duration of the noise signal [seconds]

freq_bound = [1e-7; 1e2];

freq_num = 1000;

omega = 2 * pi * logspace(log10(freq_bound(1)), log10(freq_bound(2)), freq_num)';

chan_num = 1; % Number of channels (in this case, it's a single-channel signal)

mean_white = 0; % Mean of the gaussian distribution (for white noise is zero)

u_power = 1; % Input power, which is the variance of the signal. power = variance = mean(u^2)

% Adjusting the noise amplitude using SNR (Signal-to-Noise Ratio). In 
% Mansoori's article, SNR is about 10^3 , but we choose this parameter 
% conservatively to be 10^2
desired_snr = 5e2;


% Adjustments for white_noise.m
noise_power = 1; % Noise power, which determines the variance of the Gaussian distribution. 
% It is equivalent to the variance of the signal

% Adjustments for rbs.m
clockTime = 10;
% Cloack time specifies the number of time steps during which the amplitude of 
% the signal remains constant. The higher it is, the more compressed the signal will be.


% Adjustments for piecewise_input.m
% input number(choose between 1 to 3)
input_num = 2;
%input_2
% Define the number of sampling points
min_segment_length = 1; % Minimum number of sampling points before changing value
amplitude_renge = [-4 4];

% input_3 
% Define the minimum and maximum length of each step
min_step_length = 5; % Minimum step length
max_step_length = 1000; % Maximum step length











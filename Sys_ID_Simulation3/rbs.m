% clc
% clear
% close all
%%
% This code is designed to generate various types of signals commonly used
% in system idientification. the list of these signal is as follows:
% - Random Binary Sequence (RBS)
% - Pseudo-Random Binary Sequence (PRBS)

% To generate these signals, MATLAB's command 'idinput' is utilized 
% Author: [M.M.Mansouri] | Date: ['2024-04-10'] 
% Email:[mmhdimansouri@gmail.com]
%% parameters
%%
% Experiment specifications such as sampling time, duration, and other relevant parameters.
Experiment_specifications

%% 1- generating RBS using "idinput" command
%%
t = ((0:sampling_num-1) * sampling_time).'; % Time vector

B = 1/clockTime;

band = [0 B];
range = sqrt(u_power) * [-1 1];
% [Band]: When the "band" parameter is specified, it indicates that the 
% generated input signal should have energy concentrated within a specific frequency band.
% [Range]:it specifies the amplitude range of the input signal.  
rbs_signal = idinput(sampling_num,'rbs',band,range);

% % Plot
% figure
% subplot(2, 1, 1)
% plot(t, rbs_signal, 'LineWidth', 1);
% set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
% xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
% ylabel ('RBS signal', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')
% % note: The actual units of the noise will depend on the context of your application.

%% save data sets
%%
% This section was added to the code on 2024-05-23 by M.M.Mansouri

% Creating an iddata object from the input and noise.
data_RBS = iddata([], rbs_signal ,sampling_time ,'Name' ,'RBS');
set(data_RBS,'InputName',{'input signal'})
%set(data_1,'outputName',{'prbsOutput'})

% save data sets
save('data_RBS','t','data_RBS');
return;
%% 1-1- Calculating the Discrete Fourier Transform (DFT) spectrum for the generated RBS signal with Matlab's idinput
%%

freq_reso = sampling_rate/sampling_num; % The frequency resolution [Hz]
f = ((0:sampling_num-1)*freq_reso).'; % frequency vector
%f = ((-sampling_num/2:sampling_num/2-1)*freq_reso).'; % frequency vector
% note 1: The magnitude squared of the Discrete Fourier Transform (DFT), denoted as |DFT|², 
% exhibits symmetry across the frequency axis.

RBS = fft(rbs_signal);

% plot
subplot(2, 1, 2)
plot(f, abs(RBS).^2/sampling_num,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('frequency(Hz)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('PSD (direct calculation)', 'Fontweight', 'bold', 'fontsize', 14, 'fontname','Times New Roman')

%% 2- generating PRBS using "idinput" command
%%

t = ((0:sampling_num-1) * sampling_time).'; % Time vector

clockTime = 10; 
B = 1/clockTime;

band = [0 B];
range = [-1 1];  
prbs_signal = idinput(sampling_num,'prbs',band,range);

% Plot
figure
subplot(2, 1, 1)
plot(t, prbs_signal, 'LineWidth', 1);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('PRBS signal', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')

%% 2-1- Calculating the Discrete Fourier Transform (DFT) spectrum for the generated PRBS signal with Matlab's idinput
%%

freq_reso = sampling_rate/sampling_num; % The frequency resolution [Hz]
f = ((0:sampling_num-1)*freq_reso).'; % frequency vector
%f = ((-sampling_num/2:sampling_num/2-1)*freq_reso).'; % frequency vector
% note 1: The magnitude squared of the Discrete Fourier Transform (DFT), denoted as |DFT|², 
% exhibits symmetry across the frequency axis.

MU_SINe = fft(prbs_signal);

% plot
subplot(2, 1, 2)
plot(f, abs(MU_SINe).^2/sampling_num,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('frequency(Hz)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('PSD (direct calculation)', 'Fontweight', 'bold', 'fontsize', 14, 'fontname','Times New Roman')

%% 3- generating random phase multisine using "idinput" command
%%

NumTrials = 10;
% NumTrials parameter in the idinput function determines how many times 
% the software tries different combinations of phase values for the sinusoids
% in a multisine signal to find the combination that produces the smallest 
% difference between the highest and lowest values in the signal. 

NumSinusoids = 20;
% NumSinusoids is the number of individual sinusoids added together to
% create the multi-sine.

NumPeriod = 1;
% NumPeriod represents the total number of periods across the entire domain.

clockTime = 10; 
B = 1/clockTime;

band = [0 B];
range = [-1 1]; 
mu_sine = idinput([10000 1 NumPeriod],'sine', band, range, [NumSinusoids, NumTrials]);
t = ((0:NumPeriod*(10000)-1) * sampling_time).'; % Time vector

% Plot
figure
subplot(2, 1, 1)
plot(t, mu_sine, 'LineWidth', 1);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('t (s)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('Random phase multisine signal', 'Fontweight', 'bold', 'fontsize', 20, 'fontname','Times New Roman')


%% 3-1- Calculating the Discrete Fourier Transform (DFT) spectrum for the generated random phase multisine signal with Matlab's idinput
%%
freq_reso = sampling_rate/sampling_num; % The frequency resolution [Hz]
f = ((0:sampling_num-1)*freq_reso).'; % frequency vector
%f = ((-sampling_num/2:sampling_num/2-1)*freq_reso).'; % frequency vector
% note 1: The magnitude squared of the Discrete Fourier Transform (DFT), denoted as |DFT|², 
% exhibits symmetry across the frequency axis.

MU_SINE = fft(mu_sine);

% plot
subplot(2, 1, 2)
plot(f, abs(MU_SINE).^2/sampling_num,'Linewidth',2);
set(gca, 'fontsize',20 ,'fontname' ,'Times New Roman')
xlabel ('frequency(Hz)', 'Fontweight', 'bold', 'fontsize', 20, 'fontname' ,'Times New Roman')
ylabel ('PSD (direct calculation)', 'Fontweight', 'bold', 'fontsize', 14, 'fontname','Times New Roman')
















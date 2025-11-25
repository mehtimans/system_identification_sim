
%%

% This function computes the sample cross-correlation between the input
% signal u(k) and the output signal y(k) for lags 0 to M (biased estimate).
% Inputs:
%   u         : system input signal
%   y         : system output signal
%   M         : maximum lag
% Output:
%   r_hat_yu  : column vector [r_yu(0) ... r_yu(M)]

% Author: [M.M.Mansouri] | Date: [2025-11-20] 
% Email: [mmhdimansouri@gmail.com]
%% Compute Cross-Correlation r_hat_yu for lags 0 to M
%%
function r_hat_yu = Cross_Correlation_vec(u, y, M)
    r_hat_yu = zeros(M+1, 1);  % Initialize cross-correlation array
    N = length(u);
    for tau = 0:M
        % Calculate r_hat_yu(tau) using the formula
        r_hat_yu(tau+1) = (1 / N) * sum(y(1+tau:end) .* u(1:end-tau));
    end
    % Plot the cross-correlation r_hat_yu
%     figure;
%     plot(0:M, r_hat_yu,'LineWidth', 2);
%     xlabel('Lag \tau', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman');
%     ylabel('Cross-correlation', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman');
%     title('Cross-correlation for lags 0 to M', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman');
end 


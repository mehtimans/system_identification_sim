
%%

% This function computes the sample auto-correlation of the input signal
% u(k) for lags 0 to M and constructs the corresponding (M+1)x(M+1)
% auto-correlation matrix.
% Inputs:
%   u         : system input signal
%   M         : maximum lag
% Output:
%   R_hat_u   : auto-correlation matrix R_uu

% Author: [M.M.Mansouri] | Date: [2025-11-20] 
% Email: [mmhdimansouri@gmail.com]
%% Construct the Auto-Correlation Matrix R_uu for lags 0 to M
%%
function [R_hat_u, r_hat_u]  = Auto_Correlation_matrix (u, M)
    N = length(u); % Number of samples in the input signal 
    r_hat_u = zeros(M+1, 1); % Initialize auto-correlation vector for lags 0 to M 
    R_hat_u = zeros(M+1, M+1);   % Initialize the auto-correlation matrix (size (M+1) x (M+1))
    
    for tau = 0:M
        % Calculate r_hat_uu(tau) using the formula
        r_hat_u(tau+1) = (1 / N) * sum(u(1+tau:end) .* u(1:end-tau));
    end

    for i = 1:M+1
        for j = 1:M+1
            % Fill the symmetric matrix: R_uu(i, j) corresponds to r_u(i - j)
            R_hat_u(i, j) = r_hat_u(abs(i-j) + 1);
        end
    end

    % Plot the auto-correlation values (r_hat_u)
%     figure;
%     plot(0:M, r_hat_u, 'LineWidth', 2);
%     xlabel('Lag \tau', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman');
%     ylabel('Auto-correlation', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman');
%     title('Auto-correlation for lags 0 to M', 'FontWeight', 'bold', 'FontSize', 20, 'FontName', 'Times New Roman');
end 
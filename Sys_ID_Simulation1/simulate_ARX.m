
%%
% This function simulates the ARX system used in Simulation 1, Task 2.
% Inputs:
%   u  : system input signal
%   e  : system noise sequence
%   a1, a2, a3, b1, b2 : ARX model coefficients
% Output:
%   y  : time-domain output of the system

% Author: [M.M.Mansouri] | Date: [2025-11-20] 
% Email: [mmhdimansouri@gmail.com]

%% 
% ARX model:
%   y(t) = a1*y(t-1) + a2*y(t-2) + a3*y(t-3) + b1*u(t-1) + b2*u(t-2) + e(t)
%%

function y = simulate_ARX(u, e, a1, a2, a3, b1, b2)
    N = length(u);
    y = zeros(N,1);
    for t = 1:N
        if t == 1
            y(t) = b1 * u(t) + e(t);  % No previous y values, only input and noise
        elseif t == 2
            y(t) = a1 * y(t-1) + b1 * u(t-1) + e(t);  % Use previous y(t-1)
        elseif t == 3
            y(t) = a1 * y(t-1) + a2 * y(t-2) + b1 * u(t-1) + ...
                b2 * u(t-2) + e(t);  % Use previous y(t-1), y(t-2), u(t-1), u(t-2)
        else
            y(t) = a1 * y(t-1) + a2 * y(t-2) + a3 * y(t-3) + ...
                b1 * u(t-1) + b2 * u(t-2) + e(t);  % Full ARX equation
        end
    end
end
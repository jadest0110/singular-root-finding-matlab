%% Numerical methods for a singular root
% Portfolio adaptation of undergraduate numerical analysis coursework.
% Original updates, initial values, and stopping criteria are retained.
% Plot histories now use absolute distance to the known benchmark root.
% See README.md for limitations and AI-assisted development attribution.
clear; clc; close all;

% Define function and its derivative (using sign to handle negative values)
f = @(x) sign(1 - 2./(3*x)) .* abs(1 - 2./(3*x)).^(1/3);
df = @(x) 2./(9 * x.^2) .* (abs(1 - 2./(3*x)).^(-2/3));

% True root
p_true = 2/3;
% Local exponent: alpha = 1/3

% Experimental parameters
x0 = 0.68; % Initial guess (slightly larger than true root)
tol = 1e-12;
max_iter = 30;

fprintf('****************************************\n');
fprintf('Singular Zero Problem: Numerical Methods Comparison\n');
fprintf('****************************************\n\n');

% Store results for comparison (convergence rate is a tail error-ratio diagnostic)
methods = {'Standard Newton', 'Damped Newton (λ=1/3)', 'Damped Newton (λ=1/2)', ...
           'Damped Newton (λ=2/3)', 'Adaptive Damped Newton', 'Secant Method', ...
           'Variable Transformation'};
results = cell(length(methods), 4); % {method, final error, iterations, convergence rate}

% Pre-allocate for storing errors for plotting
all_errors = cell(7,1);

%% 1. Standard Newton's Method
[x, iter, errors] = standard_newton(f, df, x0, tol, max_iter, p_true);
final_err = abs(x - p_true);
conv_rate = compute_convergence_rate(errors);
results(1,:) = {'Standard Newton', final_err, iter, conv_rate};
all_errors{1} = errors;
fprintf('Standard Newton: final error = %.2e, iterations = %d\n', final_err, iter);

%% 2. Damped Newton's Method (λ = 1/3)
lambda = 1/3;
[x, iter, errors] = damped_newton(f, df, x0, lambda, tol, max_iter, p_true);
final_err = abs(x - p_true);
conv_rate = compute_convergence_rate(errors);
results(2,:) = {sprintf('Damped Newton (λ=%.2f)', lambda), final_err, iter, conv_rate};
all_errors{2} = errors;
fprintf('Damped Newton (λ=1/3): final error = %.2e, iterations = %d\n', final_err, iter);

%% 3. Damped Newton's Method (λ = 1/2)
lambda = 1/2;
[x, iter, errors] = damped_newton(f, df, x0, lambda, tol, max_iter, p_true);
final_err = abs(x - p_true);
conv_rate = compute_convergence_rate(errors);
results(3,:) = {sprintf('Damped Newton (λ=%.2f)', lambda), final_err, iter, conv_rate};
all_errors{3} = errors;
fprintf('Damped Newton (λ=1/2): final error = %.2e, iterations = %d\n', final_err, iter);

%% 4. Damped Newton's Method (λ = 2/3)
lambda = 2/3;
[x, iter, errors] = damped_newton(f, df, x0, lambda, tol, max_iter, p_true);
final_err = abs(x - p_true);
conv_rate = compute_convergence_rate(errors);
results(4,:) = {sprintf('Damped Newton (λ=%.2f)', lambda), final_err, iter, conv_rate};
all_errors{4} = errors;
fprintf('Damped Newton (λ=2/3): final error = %.2e, iterations = %d\n', final_err, iter);

%% 5. Adaptive Damped Newton's Method
[x, iter, errors] = adaptive_newton(f, df, x0, tol, max_iter, p_true);
final_err = abs(x - p_true);
conv_rate = compute_convergence_rate(errors);
results(5,:) = {'Adaptive Damped Newton', final_err, iter, conv_rate};
all_errors{5} = errors;
fprintf('Adaptive Damped Newton: final error = %.2e, iterations = %d\n', final_err, iter);

%% 6. Secant Method
x1 = 0.69; % second initial guess
[x, iter, errors] = secant_method(f, x0, x1, tol, max_iter, p_true);
final_err = abs(x - p_true);
conv_rate = compute_convergence_rate(errors);
results(6,:) = {'Secant Method', final_err, iter, conv_rate};
all_errors{6} = errors;
fprintf('Secant Method: final error = %.2e, iterations = %d\n', final_err, iter);

%% 7. Variable Transformation Method
[x, iter, errors] = transformed_newton(x0, tol, max_iter, p_true);
final_err = abs(x - p_true);
conv_rate = compute_convergence_rate(errors);
results(7,:) = {'Variable Transformation', final_err, iter, conv_rate};
all_errors{7} = errors;
fprintf('Variable Transformation: final error = %.2e, iterations = %d\n', final_err, iter);

%% Summary table (final root error and original stopping rule)
summary_table = cell2table(results, 'VariableNames', ...
    {'Method','FinalRootError','Iterations','MeanTailErrorRatio'});
disp(summary_table);

%% Plot true root-error convergence curves on semi-log axes
figure('Color','w');
clf;
hold on;

colors = lines(7);

markers = {'s','o','^','d','x','+','*'};  

for i = 1:7
    errs = all_errors{i};
    
    if isempty(errs)
        continue;
    end
    
    errs = double(errs(:));
    
    errs(~isfinite(errs)) = NaN;
    errs(errs == 0) = 1e-16; % display floor only
    
    plot(1:length(errs), errs, ...
        'Color', colors(i,:), ...
        'LineStyle', '-', ...
        'Marker', markers{i}, ...
        'LineWidth', 1.8, ...
        'MarkerSize', 7);
end

set(gca, 'YScale', 'log');
ylim([1e-16, 1e0]);
xlim([1, max(cellfun(@length, all_errors))]);

xlabel('Iteration number', 'FontSize', 14);
ylabel('Absolute Error  |x_n - p|', 'FontSize', 14);
title('Error Convergence Curves for Different Methods', 'FontSize', 16);

legend(methods, 'Location', 'southeast', 'FontSize', 10);

grid on;
grid minor;
box on;
set(gca, 'FontSize', 12, 'LineWidth', 1.2);

%% Compute full error-ratio table (up to 30 iterations)
num_methods = length(methods);
max_ratio_rows = 30;

% ratio_matrix(n,i) = e_{n+1}/e_n for method i
ratio_matrix = NaN(max_ratio_rows, num_methods);

for i = 1:num_methods
    errs = all_errors{i};
    errs = errs(:);

    % Compute only consecutive ratios with finite, positive denominators.
    if length(errs) >= 2
        ratios = errs(2:end) ./ errs(1:end-1);
        valid = isfinite(errs(2:end)) & isfinite(errs(1:end-1)) & errs(1:end-1) > 0;
        ratios(~valid) = NaN;
        m = min(length(ratios), max_ratio_rows);
        ratio_matrix(1:m, i) = ratios(1:m);
    end
end

%% Convert to table
ratio_table = array2table(ratio_matrix, 'VariableNames', matlab.lang.makeValidName(methods));
ratio_table.Iteration = (1:max_ratio_rows)';
ratio_table = movevars(ratio_table, 'Iteration', 'Before', 1);

disp(' ');
disp('================ Full Error Ratio Table (up to 30 ratios) ================');
disp(ratio_table);

%% Plot Error Ratio Curves

figure;
hold on;

num_methods = length(methods);

colors = lines(num_methods);

for i = 1:num_methods
    ratios = ratio_matrix(:, i);

    valid_idx = isfinite(ratios);
    x = find(valid_idx);
    y = ratios(valid_idx);

    plot(x, y, '-', 'Color', colors(i,:), 'LineWidth', 1.5);
end

xlabel('Iteration');
ylabel('Error Ratio e_{n+1} / e_n');
title('Error Ratio Convergence for Different Methods');

legend(methods, 'Location', 'northeast', 'FontSize', 8);

grid on;
box on;

%% ==================== Function Definitions ====================
% 1. Standard Newton's Method
function [x, iter, errors] = standard_newton(f, df, x0, tol, max_iter, p_true)
    x = x0;
    errors = [];
    for iter = 1:max_iter
        fx = f(x);
        dfx = df(x);
        if abs(dfx) < 1e-15
            break;
        end
        x_new = x - fx / dfx;
        err = abs(x_new - x);
        errors(iter) = abs(x_new - p_true); % diagnostic only; stop on original step size
        if err < tol
            x = x_new;
            break;
        end
        x = x_new;
    end
end

%% 2. Damped Newton's Method
function [x, iter, errors] = damped_newton(f, df, x0, lambda, tol, max_iter, p_true)
    x = x0;
    errors = zeros(max_iter, 1);  
    for iter = 1:max_iter
        fx = f(x);
        dfx = df(x);

        if abs(dfx) < 1e-15 || ~isfinite(dfx)
            errors = errors(1:iter-1);
            return;
        end

        x_new = x - lambda * fx / dfx;
        err = abs(x_new - x);
        errors(iter) = abs(x_new - p_true); % diagnostic only; stop on original step size

        if err < tol
            x = x_new;
            errors = errors(1:iter);   
            return;
        end

        x = x_new;
    end

    errors = errors(1:max_iter);   
end

%% 3. Adaptive Damped Newton's Method
function [x, iter, errors] = adaptive_newton(f, df, x0, tol, max_iter, p_true)
    x = x0;
    errors = [];
    lambda = 1/3; % initial guess
    
    for iter = 1:max_iter
        fx = f(x);
        dfx = df(x);
        if abs(dfx) < 1e-15
            break;
        end
        
        % Estimate alpha using the known benchmark root; not a general unknown-root solver.
        if abs(x - p_true) > 1e-15
            alpha_est = log(abs(fx)) / log(abs(x - p_true));
            % Bound alpha to reasonable range
            alpha_est = max(0.1, min(0.5, alpha_est));
            % Set lambda = alpha_est for optimal convergence
            lambda = alpha_est;
        end
        
        x_new = x - lambda * fx / dfx;
        err = abs(x_new - x);
        errors(iter) = abs(x_new - p_true); % diagnostic only; stop on original step size
        
        if err < tol
            x = x_new;
            break;
        end
        x = x_new;
    end
end

%% 4. Secant Method
function [x, iter, errors] = secant_method(f, x0, x1, tol, max_iter, p_true)
    x_prev = x0;
    x_curr = x1;
    errors = [];
    for iter = 1:max_iter
        f_prev = f(x_prev);
        f_curr = f(x_curr);
        if abs(f_curr - f_prev) < 1e-15
            break;
        end
        x_new = x_curr - f_curr * (x_curr - x_prev) / (f_curr - f_prev);
        err = abs(x_new - x_curr);
        errors(iter) = abs(x_new - p_true); % diagnostic only; stop on original step size
        if err < tol
            x = x_new;
            break;
        end
        x_prev = x_curr;
        x_curr = x_new;
    end
    if exist('x_new', 'var')
        x = x_new;
    else
        x = x_curr;
    end
end

%% 5. Variable Transformation Method
function [x, iter, errors] = transformed_newton(x0, tol, max_iter, p_true)
% TRANSFORMED_NEWTON
% Variable transformation method based on:
%   u = f(x),   x = h(u) = 2 / (3*(1-u^3))
% Apply Newton's method to the multiple-root equation
%   g(u) = h(u) - h(0) = 0

    % inverse function h(u)
    h = @(u) 2 ./ (3 * (1 - u.^3));
    
    % root in x-space corresponds to u = 0
    % so the transformed equation is:
    % g(u) = h(u) - h(0) = 0
    % h(0) = 2/3; the transformed equation has a triple zero at u = 0.
    
    % convert initial x0 into initial u0 using u = f(x)
    % from x = 2/(3*(1-u^3))  =>  u^3 = 1 - 2/(3x)
    u = nthroot(1 - 2/(3*x0), 3);
    
    errors = zeros(max_iter, 1);
    
    for iter = 1:max_iter
        % Newton step for g(u) = h(u) - p
        %
        % h'(u) = 2*u^2 / (1-u^3)^2
        % Newton formula:
        % u_{k+1} = u_k - (h(u_k)-p)/h'(u_k)
        %
        % After simplification:
        % u_{k+1} = u_k * (2 + u_k^3) / 3
        u = u * (2 + u^3) / 3;
        
        % map back to x-space
        x = h(u);
        
        % record absolute error in x
        errors(iter) = abs(x - p_true);
        
        % stopping criterion
        if errors(iter) < tol
            errors = errors(1:iter);
            return;
        end
    end
    
    % trim error vector if max_iter is reached
    errors = errors(1:iter);
end

%% Helper function to compute average convergence rate (error ratio)
function rate = compute_convergence_rate(errors)
    if length(errors) < 3
        rate = NaN;
        return;
    end

    ratios = errors(2:end) ./ errors(1:end-1);
    ratios = ratios(isfinite(ratios) & errors(1:end-1) > 0);   

    if isempty(ratios)
        rate = NaN;
        return;
    end

    start_idx = max(1, length(ratios) - 2);   
    rate = mean(ratios(start_idx:end));
end
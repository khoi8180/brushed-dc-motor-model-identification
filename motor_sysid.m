%% motor_sysid.m
% Manual Gauss-Newton Nonlinear Least-Squares System Identification
% Using the (a, b, td) parameterization:
%   theta(t - td) = a*(t - td) - b*(exp(a*(t - td)/b) - 1),   t > td
%   where tau = -b / a  (with b < 0) and K_DC = (a * rad_per_cnt) / V_step

clear; clc;

%% --- Physical & Test Constants ---
Ts      = 0.001;            % 1 kHz sampling period (s)
V_step  = 0.40 * 12.2;      % 40% PWM on 12.2 V supply = 4.88 V
CPR     = 4 * 11 * 30;      % 1320 cnt/rev (4x quadrature)
rad_cnt = 2 * pi / CPR;     % rad/cnt
win_ms  = 500;              % 0..500 ms fit window (~8*tau)

%% --- 1. Load Raw Data ---
raw  = readtable('sampling.txt');
t_all = raw.t_ms * Ts;
mask  = raw.t_ms <= win_ms;
t_fit = t_all(mask);

i_05 = find(raw.t_ms == 500,  1);
i_20 = find(raw.t_ms == 2000, 1);

motors = {'Left', raw.L_cnt; 'Right', raw.R_cnt};

%% --- 2. Initial Guess from (0.5 s, 2.0 s) Line -> Gauss-Newton on 0..500 ms ---
for m = 1:2
    name  = motors{m, 1};
    y_all = motors{m, 2};
    y_fit = y_all(mask);

    % Level-1 initial guess matching your derivation:
    a0  = (y_all(i_20) - y_all(i_05)) / (t_all(i_20) - t_all(i_05));
    b0  = y_all(i_05) - a0 * t_all(i_05);   % line intercept at t=0 (-288 / -874/3)
    td0 = 0.062;                            % initial delay guess (s)
    % Note: shifting the intercept to t = td0 (b0_shifted = b0 + a0*td0) cuts ~1-2 iters,
    % but Gauss-Newton converges smoothly directly from b0 as well.

    [a, b, td, rmse, iters] = fit_theta_gn(t_fit, y_fit, [a0; b0; td0]);
    tau = -b / a;
    wss = a * rad_cnt;
    KDC = wss / V_step;

    fprintf('=== %s Motor (%d GN iters) ===\n', name, iters);
    fprintf('  Initial p0 : a0 = %.2f cnt/s, b0 = %.2f cnt, td0 = %.1f ms\n', a0, b0, td0*1000);
    fprintf('  Converged  : a  = %.2f cnt/s, b  = %.2f cnt, td  = %.3f ms\n', a, b, td*1000);
    fprintf('  tau = -b/a = %.3f ms\n', tau*1000);
    fprintf('  omega_ss   = %.3f rad/s  ->  K_DC = %.4f (rad/s)/V\n', wss, KDC);
    fprintf('  RMSE       = %.4f cnt\n', rmse);
    fprintf('  G_%s(s)     = %.3f / (%.4f*s + 1)\n\n', name(1), KDC, tau);
end

%% --- Analytical Gauss-Newton Solver in (a, b, td) ---
function [a, b, td, rmse, k] = fit_theta_gn(t, y, p0)
    p = p0(:);  % p = [a; b; td]
    for k = 1:50
        a = p(1); b = p(2); td = p(3);
        active = t > td;
        dt = max(t - td, 0);
        u  = (a / b) * dt;
        E  = exp(u);

        % Predicted curve: theta(t - td) = a*dt - b*(exp(a*dt/b) - 1)
        f = active .* (a * dt - b * (E - 1));
        e = y - f;  % residual

        % Exact analytical Jacobian J = [df/da, df/db, df/dtd]
        J = [ active .* (dt .* (1 - E)), ...
              active .* (-(E - 1) + u .* E), ...
              active .* (-a * (1 - E)) ];

        % Moore-Penrose pseudoinverse step: dp = (J' * J) \ (J' * e)
        dp = (J' * J) \ (J' * e);
        p  = p + dp;

        if norm(dp ./ max(abs(p), 1e-6)) < 1e-10
            break;
        end
    end
    a = p(1); b = p(2); td = p(3);
    dt = max(t - td, 0);
    f  = (t > td) .* (a * dt - b * (exp((a / b) * dt) - 1));
    rmse = sqrt(mean((y - f).^2));
end

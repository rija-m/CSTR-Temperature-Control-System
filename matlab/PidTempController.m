%% PID REACTOR TEMPERATURE CONTROLLER
% This project was independently conceived, developed, and implemented by. Rija Miah
% This code, its extended C++ project, the coupled 3d simulations, 
% any external equations, methods, assumptions, or technical information 
% used in the development of the project are identified and referenced 
% throughout the accompanying technical paper.
% This is a simulated temperature controller modeled/for a 
% Jacketed CSTR (continuous stirred tank reactor) with an exothermic
% first-order reaction A -> B. A PID controller manipulates the coolant
% (jacket) temperature to hold the reactor temperature at a setpoint.
% P.S all 
%
% Features:
%   - Nonlinear CSTR model (mass balance + energy balance)
%   - Discrete PID with filtered derivative
%   - Actuator saturation with anti-windup (conditional integration)
%   - Setpoint changes and a feed temperature disturbance
%   - Performance metrics (overshoot, settling time, IAE)
%   - Open-loop vs closed-loop comparison
%
% No toolboxes needed. Tested on MATLAB R2016b and newer
% (local functions in scripts are used, so keep them at the bottom or in a separate script. 
% I recommended keeping them at the bottom for easier access and to prevent syntax error).

clear; clc; close all;

%% 1. REACTOR PARAMETERS
p.q    = 100;      % Feed flow rate                [L/min]
p.V    = 100;      % Reactor volume                [L]
p.rho  = 1000;     % Density                       [g/L]
p.Cp   = 0.239;    % Heat capacity                 [J/(g K)]
p.dH   = -5e4;     % Heat of reaction              [J/mol]
p.ER   = 8750;     % Activation energy / R         [K]
p.k0   = 7.2e10;   % Pre-exponential factor        [1/min]
p.UA   = 5e4;      % Heat transfer coefficient*area [J/(min K)]
p.CAf  = 1.0;      % Feed concentration            [mol/L]

% Nominal steady state
Tc_nom = 300;      % Coolant temperature           [K]
Tf_nom = 350;      % Feed temperature              [K]
CA0    = 0.5;      % Initial concentration         [mol/L]
T0     = 350;      % Initial reactor temperature   [K]

%% 2. PID SETTINGS
Kp    = 10;        % Proportional gain             [K coolant / K error]
Ki    = 10;        % Integral gain                 [K / (K min)]
Kd    = 0.5;       % Derivative gain               [K min / K]
tauD  = 0.05;      % Derivative filter time const  [min]
u_min = 280;       % Min coolant temperature       [K]
u_max = 320;       % Max coolant temperature       [K]
u_bias = Tc_nom;   % Controller output bias        [K]

%% 3. SIMULATION SETTINGS
dt   = 0.01;       % Controller sample time        [min]
tend = 40;         % Simulation length             [min]
t    = 0:dt:tend;
N    = numel(t);

% Setpoint profile: hold, step up, step back down
SP = T0 * ones(1, N);
SP(t >= 5  & t < 15) = 355;
SP(t >= 15)          = 350;

% Disturbance: feed temperature drops at t = 25 min
Tf = Tf_nom * ones(1, N);
Tf(t >= 25) = 345;

%% 4. STORAGE
T   = zeros(1, N);   CA = zeros(1, N);
u   = zeros(1, N);   e  = zeros(1, N);
P_t = zeros(1, N);   I_t = zeros(1, N);   D_t = zeros(1, N);

T(1) = T0;  CA(1) = CA0;
integral = 0;
d_filt   = 0;
e_prev   = SP(1) - T(1);

%% 5. CLOSED-LOOP SIMULATION
for k = 1:N-1
    % --- Error ---
    e(k) = SP(k) - T(k);

    % --- Filtered derivative (first-order low pass on de/dt) ---
    d_raw  = (e(k) - e_prev) / dt;
    d_filt = d_filt + dt * (d_raw - d_filt) / tauD;

    % --- PID terms ---
    P = Kp * e(k);
    D = Kd * d_filt;
    u_unsat = u_bias + P + integral + D;

    % --- Saturation ---
    u(k) = min(max(u_unsat, u_min), u_max);

    % --- Anti-windup: stop integrating if saturated and error pushes further ---
    saturated = (u_unsat ~= u(k));
    pushing   = (sign(e(k)) == sign(u_unsat - u(k)));
    if ~(saturated && pushing)
        integral = integral + Ki * e(k) * dt;
    end

    P_t(k) = P;  I_t(k) = integral;  D_t(k) = D;
    e_prev = e(k);

    % --- Advance the reactor one sample ---
    [~, X] = ode45(@(tt, x) cstr(tt, x, u(k), Tf(k), p), [0 dt], [CA(k); T(k)]);
    CA(k+1) = X(end, 1);
    T(k+1)  = X(end, 2);
end
e(N) = SP(N) - T(N);  u(N) = u(N-1);

%% 6. OPEN-LOOP COMPARISON (coolant fixed at nominal)
T_ol  = zeros(1, N);  CA_ol = zeros(1, N);
T_ol(1) = T0;  CA_ol(1) = CA0;
for k = 1:N-1
    [~, X] = ode45(@(tt, x) cstr(tt, x, Tc_nom, Tf(k), p), [0 dt], [CA_ol(k); T_ol(k)]);
    CA_ol(k+1) = X(end, 1);
    T_ol(k+1)  = X(end, 2);
end

%% 7. PERFORMANCE METRICS (for the 355 K setpoint step at t = 5 min)
idx  = (t >= 5) & (t < 15);
tt   = t(idx) - 5;
Ts   = T(idx);
step = 355 - 350;

overshoot = max(0, (max(Ts) - 355) / step * 100);

band     = 0.02 * step;                          % 2 percent settling band
outside  = find(abs(Ts - 355) > band, 1, 'last');
if isempty(outside)
    t_settle = 0;
elseif outside == numel(Ts)
    t_settle = NaN;
else
    t_settle = tt(outside + 1);
end

IAE  = trapz(t, abs(e));
ISE  = trapz(t, e.^2);
dist = (t >= 25);
max_dev = max(abs(T(dist) - 350));

fprintf('\n===== PID REACTOR CONTROLLER RESULTS =====\n');
fprintf('Kp = %.2f, Ki = %.2f, Kd = %.2f\n', Kp, Ki, Kd);
fprintf('Overshoot (355 K step):      %.2f %%\n', overshoot);
fprintf('2%% settling time:            %.2f min\n', t_settle);
fprintf('IAE (whole run):             %.3f K min\n', IAE);
fprintf('ISE (whole run):             %.3f K^2 min\n', ISE);
fprintf('Max deviation after dist.:   %.3f K\n', max_dev);
fprintf('Final temperature error:     %.2e K\n', abs(e(end)));

%% 8. PLOTS
figure('Name', 'PID Reactor Temperature Control', 'Position', [100 50 950 800]);

subplot(4,1,1);
plot(t, SP, 'k--', 'LineWidth', 1.5); hold on;
plot(t, T,  'b',   'LineWidth', 1.8);
plot(t, T_ol, 'r:', 'LineWidth', 1.5);
grid on; ylabel('Temperature [K]');
legend('Setpoint', 'Closed loop (PID)', 'Open loop', 'Location', 'best');
title('Reactor Temperature');

subplot(4,1,2);
plot(t, u, 'm', 'LineWidth', 1.6); hold on;
yline(u_min, 'k:'); yline(u_max, 'k:');
grid on; ylabel('Coolant T [K]');
title('Controller Output (Manipulated Variable)');

subplot(4,1,3);
plot(t, Tf, 'Color', [0.85 0.4 0], 'LineWidth', 1.6);
grid on; ylabel('Feed T [K]');
title('Disturbance: Feed Temperature');

subplot(4,1,4);
plot(t, CA, 'g', 'LineWidth', 1.8); hold on;
plot(t, CA_ol, 'r:', 'LineWidth', 1.5);
grid on; ylabel('C_A [mol/L]'); xlabel('Time [min]');
legend('Closed loop', 'Open loop', 'Location', 'best');
title('Reactant Concentration');

figure('Name', 'PID Term Breakdown', 'Position', [150 100 900 450]);
plot(t, P_t, 'LineWidth', 1.4); hold on;
plot(t, I_t, 'LineWidth', 1.4);
plot(t, D_t, 'LineWidth', 1.4);
grid on; xlabel('Time [min]'); ylabel('Contribution [K]');
legend('Proportional', 'Integral', 'Derivative', 'Location', 'best');
title('Individual PID Term Contributions');

%% ===================== LOCAL FUNCTIONS =====================
function dxdt = cstr(~, x, Tc, Tf, p)
% CSTR model. States: x(1) = CA [mol/L], x(2) = T [K]
    CA = x(1);
    T  = x(2);
    k  = p.k0 * exp(-p.ER / T);                        % Arrhenius rate [1/min]

    dCA = p.q/p.V * (p.CAf - CA) - k * CA;             % Mass balance
    dT  = p.q/p.V * (Tf - T) ...                        % Convective flow
        + (-p.dH) / (p.rho * p.Cp) * k * CA ...         % Heat of reaction
        + p.UA / (p.V * p.rho * p.Cp) * (Tc - T);       % Jacket cooling

    dxdt = [dCA; dT];
end
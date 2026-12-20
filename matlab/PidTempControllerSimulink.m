%% BUILD SIMULINK MODEL: PID REACTOR TEMPERATURE CONTROLLER
% Run this script once. It builds the Simulink model from code, saves it,
% runs the simulation, and plots the results.
%
% Same jacketed CSTR and test sequence as PID_Reactor_Temperature_Controller.m
%   - Setpoint: 350 K, steps to 355 K at 5 min, back to 350 K at 15 min
%   - Disturbance: feed temperature drops 350 K to 345 K at 25 min
%   - Controller: PID block (Kp = 10, Ki = 10, Kd = 0.5) with clamping
%     anti-windup, output limited to 280 K to 320 K coolant temperature
%
% Requires: MATLAB + Simulink, R2017a or newer.
% The PID controller block is the only block that needs no toolbox.
 
clear; clc; close all;
 
%% 1. PARAMETERS
q   = 100;      % Feed flow rate                 [L/min]
V   = 100;      % Reactor volume                 [L]
rho = 1000;     % Density                        [g/L]
Cp  = 0.239;    % Heat capacity                  [J/(g K)]
dH  = -5e4;     % Heat of reaction               [J/mol]
ER  = 8750;     % Activation energy / R          [K]
k0  = 7.2e10;   % Pre-exponential factor         [1/min]
UA  = 5e4;      % Heat transfer coeff. * area    [J/(min K)]
CAf = 1.0;      % Feed concentration             [mol/L]
 
Kp = 10;  Ki = 10;  Kd = 0.5;
N  = 20;                  % Derivative filter coefficient (= 1/tauD, tauD = 0.05 min)
Tc_nom = 300;             % Coolant bias / nominal coolant temperature [K]
u_min  = 280;  u_max = 320;
 
CA0 = 0.5;  T0 = 350;  Tf_nom = 350;
tend = 40;
 
%% 2. CREATE MODEL
mdl = 'PID_Reactor_Model';
if bdIsLoaded(mdl), close_system(mdl, 0); end
new_system(mdl);
open_system(mdl);
 
% Helper to add a block and place it
add = @(src, name, pos) add_block(src, [mdl '/' name], 'Position', pos);
 
%% 3. ADD BLOCKS
% --- Setpoint: 350 K + step(+5 at t=5) + step(-5 at t=15) ---
add('simulink/Sources/Constant', 'SP_base',  [30 30 80 60]);
add('simulink/Sources/Step',     'SP_step1', [30 80 80 110]);
add('simulink/Sources/Step',     'SP_step2', [30 130 80 160]);
add('simulink/Math Operations/Sum', 'SP_sum', [130 70 160 130]);
set_param([mdl '/SP_base'],  'Value', num2str(T0));
set_param([mdl '/SP_step1'], 'Time', '5',  'Before', '0', 'After', '5');
set_param([mdl '/SP_step2'], 'Time', '15', 'Before', '0', 'After', '-5');
set_param([mdl '/SP_sum'],   'Inputs', '+++');
 
% --- Error junction, PID, coolant bias ---
add('simulink/Math Operations/Sum', 'Error_sum', [210 85 240 115]);
set_param([mdl '/Error_sum'], 'Inputs', '+-');
 
add('simulink/Continuous/PID Controller', 'PID', [290 70 380 130]);
set_param([mdl '/PID'], 'Controller', 'PID');
set_param([mdl '/PID'], 'P', num2str(Kp), 'I', num2str(Ki), ...
                        'D', num2str(Kd), 'N', num2str(N));
set_param([mdl '/PID'], 'LimitOutput', 'on');
set_param([mdl '/PID'], 'UpperSaturationLimit', num2str(u_max - Tc_nom), ...
                        'LowerSaturationLimit', num2str(u_min - Tc_nom));
set_param([mdl '/PID'], 'AntiWindupMode', 'clamping');
 
add('simulink/Math Operations/Bias', 'Bias', [420 85 470 115]);
set_param([mdl '/Bias'], 'Bias', num2str(Tc_nom));
 
% --- Disturbance: feed temperature 350 K, steps -5 K at t = 25 ---
add('simulink/Sources/Constant', 'Tf_base', [290 250 340 280]);
add('simulink/Sources/Step',     'Tf_step', [290 300 340 330]);
add('simulink/Math Operations/Sum', 'Tf_sum', [380 265 410 315]);
set_param([mdl '/Tf_base'], 'Value', num2str(Tf_nom));
set_param([mdl '/Tf_step'], 'Time', '25', 'Before', '0', 'After', '-5');
set_param([mdl '/Tf_sum'],  'Inputs', '++');
 
% --- Reactor: Mux packs [CA; T; Tc; Tf] for the two rate equations ---
add('simulink/Signal Routing/Mux', 'Mux_in', [520 110 530 290]);
set_param([mdl '/Mux_in'], 'Inputs', '4', 'DisplayOption', 'bar');
 
fcnCA = sprintf('%g/%g*(%g-u(1)) - %g*exp(-%g/u(2))*u(1)', ...
                q, V, CAf, k0, ER);
fcnT  = sprintf(['%g/%g*(u(4)-u(2)) + (%g)/(%g*%g)*%g*exp(-%g/u(2))*u(1)' ...
                 ' + %g/(%g*%g*%g)*(u(3)-u(2))'], ...
                q, V, -dH, rho, Cp, k0, ER, UA, V, rho, Cp);
 
add('simulink/User-Defined Functions/Fcn', 'dCA_dt', [590 120 760 150]);
add('simulink/User-Defined Functions/Fcn', 'dT_dt',  [590 220 760 250]);
set_param([mdl '/dCA_dt'], 'Expr', fcnCA);
set_param([mdl '/dT_dt'],  'Expr', fcnT);
 
add('simulink/Continuous/Integrator', 'Int_CA', [810 120 850 150]);
add('simulink/Continuous/Integrator', 'Int_T',  [810 220 850 250]);
set_param([mdl '/Int_CA'], 'InitialCondition', num2str(CA0));
set_param([mdl '/Int_T'],  'InitialCondition', num2str(T0));
 
% --- Scopes and logging ---
add('simulink/Signal Routing/Mux', 'Mux_scope', [930 330 935 370]);
set_param([mdl '/Mux_scope'], 'Inputs', '2', 'DisplayOption', 'bar');
add('simulink/Sinks/Scope', 'Scope_T',  [980 325 1020 375]);
add('simulink/Sinks/Scope', 'Scope_Tc', [930 410 970 440]);
add('simulink/Sinks/Scope', 'Scope_CA', [930 60 970 90]);
 
add('simulink/Sinks/To Workspace', 'ToWS_T',  [1000 160 1090 190]);
add('simulink/Sinks/To Workspace', 'ToWS_SP', [1000 200 1090 230]);
add('simulink/Sinks/To Workspace', 'ToWS_Tc', [1000 450 1090 480]);
add('simulink/Sinks/To Workspace', 'ToWS_CA', [1000 100 1090 130]);
set_param([mdl '/ToWS_T'],  'VariableName', 'T_log',  'SaveFormat', 'Timeseries');
set_param([mdl '/ToWS_SP'], 'VariableName', 'SP_log', 'SaveFormat', 'Timeseries');
set_param([mdl '/ToWS_Tc'], 'VariableName', 'Tc_log', 'SaveFormat', 'Timeseries');
set_param([mdl '/ToWS_CA'], 'VariableName', 'CA_log', 'SaveFormat', 'Timeseries');
 
%% 4. WIRE THE BLOCKS
ln = @(a, b) add_line(mdl, a, b, 'autorouting', 'smart');
 
% Setpoint
ln('SP_base/1',  'SP_sum/1');
ln('SP_step1/1', 'SP_sum/2');
ln('SP_step2/1', 'SP_sum/3');
 
% Control loop
ln('SP_sum/1',    'Error_sum/1');
ln('Int_T/1',     'Error_sum/2');     % feedback of reactor temperature
ln('Error_sum/1', 'PID/1');
ln('PID/1',       'Bias/1');
 
% Reactor inputs: [CA; T; Tc; Tf]
ln('Int_CA/1', 'Mux_in/1');
ln('Int_T/1',  'Mux_in/2');
ln('Bias/1',   'Mux_in/3');
ln('Tf_base/1', 'Tf_sum/1');
ln('Tf_step/1', 'Tf_sum/2');
ln('Tf_sum/1',  'Mux_in/4');
 
% Reactor equations and states
ln('Mux_in/1', 'dCA_dt/1');
ln('Mux_in/1', 'dT_dt/1');
ln('dCA_dt/1', 'Int_CA/1');
ln('dT_dt/1',  'Int_T/1');
 
% Scopes and logging
ln('SP_sum/1', 'Mux_scope/1');
ln('Int_T/1',  'Mux_scope/2');
ln('Mux_scope/1', 'Scope_T/1');
ln('Bias/1',   'Scope_Tc/1');
ln('Int_CA/1', 'Scope_CA/1');
ln('Int_T/1',  'ToWS_T/1');
ln('SP_sum/1', 'ToWS_SP/1');
ln('Bias/1',   'ToWS_Tc/1');
ln('Int_CA/1', 'ToWS_CA/1');
 
%% 5. SOLVER SETTINGS AND SAVE
set_param(mdl, 'Solver', 'ode45', 'StopTime', num2str(tend), ...
               'MaxStep', '0.05', 'RelTol', '1e-6');
save_system(mdl, mdl);
fprintf('Model "%s" built and saved.\n', mdl);
 
%% 6. RUN
out = sim(mdl);
 
T_ts  = out.get('T_log');
SP_ts = out.get('SP_log');
Tc_ts = out.get('Tc_log');
CA_ts = out.get('CA_log');
 
% Put every signal on the same time vector (guards against length mismatches)
t     = T_ts.Time(:);
SP_ts = resample(SP_ts, t);
Tc_ts = resample(Tc_ts, t);
CA_ts = resample(CA_ts, t);
 
% Force plain column vectors (guards against 1x1xN data shapes)
T   = squeeze(T_ts.Data);   T   = T(:);
SP  = squeeze(SP_ts.Data);  SP  = SP(:);
Tc  = squeeze(Tc_ts.Data);  Tc  = Tc(:);
CA  = squeeze(CA_ts.Data);  CA  = CA(:);
e   = SP - T;
 
%% 7. METRICS (355 K setpoint step at t = 5 min)
idx = (t >= 5) & (t < 15);
overshoot = max(0, (max(T(idx)) - 355) / 5 * 100);
IAE = trapz(t, abs(e));
ISE = trapz(t, e.^2);
dist = (t >= 25);
max_dev = max(abs(T(dist) - 350));
 
fprintf('\n===== SIMULINK PID REACTOR RESULTS =====\n');
fprintf('Kp = %.2f, Ki = %.2f, Kd = %.2f\n', Kp, Ki, Kd);
fprintf('Overshoot (355 K step):    %.2f %%\n', overshoot);
fprintf('IAE:                       %.3f K min\n', IAE);
fprintf('ISE:                       %.3f K^2 min\n', ISE);
fprintf('Max dev. after dist.:      %.3f K\n', max_dev);
fprintf('Final temperature error:   %.2e K\n', abs(e(end)));
 
%% 8. PLOTS
figure('Name', 'Simulink PID Reactor Results', 'Position', [100 50 900 750]);
 
subplot(3,1,1);
plot(t, SP, 'k--', 'LineWidth', 1.5); hold on;
plot(t, T,  'b',   'LineWidth', 1.8);
grid on; ylabel('Temperature [K]');
legend('Setpoint', 'Reactor T', 'Location', 'best');
title('Reactor Temperature (Simulink)');
 
subplot(3,1,2);
plot(t, Tc, 'm', 'LineWidth', 1.6); hold on;
plot([0 tend], [u_min u_min], 'k:');
plot([0 tend], [u_max u_max], 'k:');
grid on; ylabel('Coolant T [K]');
title('Controller Output');
 
subplot(3,1,3);
plot(t, CA, 'g', 'LineWidth', 1.8);
grid on; ylabel('C_A [mol/L]'); xlabel('Time [min]');
title('Reactant Concentration');
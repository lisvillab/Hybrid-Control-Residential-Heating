
%% =========================================================
% EECS 563 - PHASE 4
% HYBRID MODEL PREDICTIVE CONTROL (MPC)
%
% Binary ON/OFF residential heating system
% Exhaustive enumeration of switching sequences
%
% Simulation:
% 1-day warm-up + 7-day evaluation
%
% Plant sampling: 1 minute
% MPC update: 10 minutes
% Prediction horizon: 60 minutes
%
% No Optimization Toolbox required
%% =========================================================

clear;
clc;
close all;

%% 1. THERMAL SYSTEM PARAMETERS

p.R = 0.01;                 % Thermal resistance [degC/W]
p.C = 1e7;                  % Thermal capacitance [J/degC]

p.P_heater = 4000;          % Heater thermal power [W]
p.P_electric = 4000;        % Electrical power [W]

p.dt = 60;                  % Plant sampling interval [s]
p.dt_mpc = 600;             % MPC update interval [s]

p.T_initial = 21;           % Initial indoor temperature [degC]
p.T_ref = 21;               % Reference temperature [degC]

p.T_min = 20;               % Minimum comfort temperature
p.T_max = 22;               % Maximum comfort temperature

p.warmup_days = 1;
p.sim_days = 7;

%% 2. MPC CONFIGURATION

mpc.Np = 6;                 % Prediction horizon steps
mpc.dt = p.dt_mpc;

% Initial objective weights
mpc.wT = 0.4;               % Temperature tracking
mpc.wE = 0.4;               % Energy consumption
mpc.wS = 0.2;               % Switching frequency
mpc.wV = 5.0;               % Comfort violation penalty

% Normalization
mpc.error_scale = 1;        % [degC]

mpc.energy_scale = ...
    p.P_electric*mpc.dt/3.6e6;  % [kWh/step]

% Exact discrete-time prediction model
mpc.a = exp(-mpc.dt/(p.R*p.C));

mpc.b = p.R*p.P_heater*(1-mpc.a);

% Generate all binary switching sequences
nSequences = 2^mpc.Np;

sequences = zeros(nSequences,mpc.Np);

for i = 0:nSequences-1

    sequences(i+1,:) = ...
        bitget(uint32(i),mpc.Np:-1:1);

end

fprintf('========================================\n');
fprintf('PHASE 4 - HYBRID MPC CONFIGURATION\n');
fprintf('========================================\n');

fprintf('Prediction horizon: %d steps\n',mpc.Np);

fprintf('Prediction duration: %.1f minutes\n', ...
    mpc.Np*mpc.dt/60);

fprintf('MPC update interval: %.1f minutes\n', ...
    p.dt_mpc/60);

fprintf('Candidate sequences: %d\n',nSequences);

%% 3. SIMULATION TIME AND WEATHER PROFILE

total_days = p.warmup_days+p.sim_days;

total_seconds = total_days*24*3600;

t = 0:p.dt:total_seconds;

time_hours = t/3600;
time_days = t/(24*3600);

N = numel(t);

% Same synthetic outdoor temperature profile as Phase 3B
T_out = 2+8*sin(2*pi*time_hours/24);

fprintf('\n=== WEATHER PROFILE ===\n');

fprintf('Minimum outdoor temperature: %.2f degC\n', ...
    min(T_out));

fprintf('Maximum outdoor temperature: %.2f degC\n', ...
    max(T_out));

%% 4. INITIALIZE SIMULATION

T = zeros(1,N);

% Control input is defined over N-1 intervals
u = zeros(1,N-1);

T(1) = p.T_initial;

heater_state = 0;

steps_per_mpc = round(p.dt_mpc/p.dt);

if abs(steps_per_mpc*p.dt-p.dt_mpc)>1e-9

    error('MPC update interval must be a multiple of plant step.');

end

optimization_times = [];
optimization_costs = [];

%% 5. RUN HYBRID MPC SIMULATION

fprintf('\nRunning Hybrid MPC simulation...\n');

simulation_start = tic;

for k = 1:N-1

    % Re-optimize at MPC update instants
    if mod(k-1,steps_per_mpc)==0

        T_current = T(k);

        % Predict outdoor temperature over horizon
        T_forecast = zeros(1,mpc.Np);

        for j = 1:mpc.Np

            future_time = t(k)+(j-1)*mpc.dt;

            % Perfect forecast of synthetic weather
            T_forecast(j) = ...
                2+8*sin(2*pi*future_time/(24*3600));

        end

        % Solve binary MPC optimization
        optimization_start = tic;

        [heater_state,bestCost] = ...
            solve_binary_mpc( ...
            T_current,heater_state, ...
            T_forecast,sequences,p,mpc);

        optimization_times(end+1) = ...
            toc(optimization_start);

        optimization_costs(end+1) = bestCost;

    end

    % Apply first optimal control action
    u(k) = heater_state;

    % Plant dynamics: same Euler model as Phase 3B
    dTdt = ...
        (T_out(k)-T(k))/(p.R*p.C) ...
        +(p.P_heater/p.C)*heater_state;

    T(k+1) = T(k)+p.dt*dTdt;

end

total_runtime = toc(simulation_start);

fprintf('Simulation completed successfully.\n');

fprintf('Total simulation runtime: %.3f seconds\n', ...
    total_runtime);

%% 6. EXTRACT SEVEN-DAY EVALUATION PERIOD

warmup_steps = round( ...
    p.warmup_days*24*3600/p.dt);

first_eval = warmup_steps+1;

% Indoor temperature over evaluation period
T_eval = T(first_eval:end-1);

% Include final temperature sample for plotting
T_plot = T(first_eval:end);

% Control input over evaluation intervals
u_eval = u(first_eval:end);

% Outdoor temperature includes final sample
T_out_eval = T_out(first_eval:end);

% Evaluation time includes final sample
time_eval = ...
    (t(first_eval:end)-t(first_eval))/(24*3600);

% Time vector for interval-based signals
time_control = time_eval(1:end-1);

% Validate dimensions
assert(numel(time_eval)==numel(T_plot), ...
    'Indoor temperature and time vectors must match.');

assert(numel(time_eval)==numel(T_out_eval), ...
    'Outdoor temperature and time vectors must match.');

assert(numel(time_control)==numel(u_eval), ...
    'Control input and time vectors must match.');

%% 7. PERFORMANCE METRICS

% Energy consumption
energy_total = ...
    sum(u_eval)*p.P_electric*p.dt/3.6e6;

energy_per_day = energy_total/p.sim_days;

% Temperature tracking error
error_T = T_eval-p.T_ref;

MSE = mean(error_T.^2);

RMSE = sqrt(MSE);

MAE = mean(abs(error_T));

% Switching frequency
if first_eval>1

    previous_state = u(first_eval-1);

else

    previous_state = 0;

end

switches = sum(abs(diff( ...
    [previous_state,u_eval])));

switches_per_day = switches/p.sim_days;

% Comfort violations
violations = ...
    (T_eval<p.T_min) | ...
    (T_eval>p.T_max);

comfort_hours = ...
    sum(violations)*p.dt/3600;

comfort_hours_per_day = ...
    comfort_hours/p.sim_days;

% Heater duty cycle
duty_cycle = 100*mean(u_eval);

%% 8. PRINT MPC PERFORMANCE

fprintf('\n========================================\n');
fprintf('PHASE 4 - HYBRID MPC RESULTS\n');
fprintf('========================================\n');

fprintf('Evaluation duration: %d days\n',p.sim_days);

fprintf('Warm-up duration: %d day(s)\n',p.warmup_days);

fprintf('\nDaily energy: %.3f kWh/day\n', ...
    energy_per_day);

fprintf('RMSE: %.4f degC\n',RMSE);

fprintf('MAE: %.4f degC\n',MAE);

fprintf('MSE: %.4f degC^2\n',MSE);

fprintf('Switching: %.3f events/day\n', ...
    switches_per_day);

fprintf('Comfort violation: %.4f h/day\n', ...
    comfort_hours_per_day);

fprintf('Heater duty cycle: %.2f %%\n',duty_cycle);

fprintf('Minimum indoor temperature: %.3f degC\n', ...
    min(T_plot));

fprintf('Maximum indoor temperature: %.3f degC\n', ...
    max(T_plot));

%% 9. COMPUTATIONAL PERFORMANCE

fprintf('\n=== COMPUTATIONAL PERFORMANCE ===\n');

fprintf('MPC optimization calls: %d\n', ...
    numel(optimization_times));

fprintf('Mean optimization time: %.6f s\n', ...
    mean(optimization_times));

fprintf('Maximum optimization time: %.6f s\n', ...
    max(optimization_times));

fprintf('Total simulation runtime: %.3f s\n', ...
    total_runtime);

%% 10. NORMALIZED COMPARISON OBJECTIVE

% Same normalization references as Phase 3B
E_ref = 47.5143;
MSE_ref = 0.3380;
S_ref = 7.3571;

wE = 0.4;
wT = 0.4;
wS = 0.2;

J = ...
    wE*(energy_per_day/E_ref) ...
    +wT*(MSE/MSE_ref) ...
    +wS*(switches_per_day/S_ref);

fprintf('\n=== PHASE 3B COMPARISON OBJECTIVE ===\n');

fprintf('Hybrid MPC normalized J: %.4f\n',J);

%% 11. FIGURE 1 - INDOOR TEMPERATURE

figure('Name','Phase 4 - Indoor Temperature');

plot(time_eval,T_plot,'b', ...
    'LineWidth',1.2);

hold on;

yline(p.T_ref,'k--','Reference');

yline(p.T_min,'r:','Minimum comfort');

yline(p.T_max,'r:','Maximum comfort');

grid on;

xlabel('Evaluation time [days]');

ylabel('Indoor temperature [degC]');

title('Hybrid MPC - Indoor Temperature');

%% 12. FIGURE 2 - HEATER ON/OFF STATE

figure('Name','Phase 4 - Heater State');

stairs(time_control,u_eval, ...
    'LineWidth',1.2);

grid on;

xlabel('Evaluation time [days]');

ylabel('Heater state');

title('Hybrid MPC - Heater Switching');

ylim([-0.1 1.1]);

yticks([0 1]);

yticklabels({'OFF','ON'});

%% 13. FIGURE 3 - TEMPERATURE PROFILES
% CORRECTED: Both signals use matching time vectors

figure('Name','Phase 4 - Temperature Profiles');

subplot(2,1,1);

plot(time_eval,T_plot,'b', ...
    'LineWidth',1.2);

hold on;

yline(p.T_ref,'k--','Reference');

grid on;

xlabel('Evaluation time [days]');

ylabel('Indoor T [degC]');

title('Indoor Temperature');

subplot(2,1,2);

% Corrected plotting statement
plot(time_eval,T_out_eval,'r', ...
    'LineWidth',1.2);

grid on;

xlabel('Evaluation time [days]');

ylabel('Outdoor T [degC]');

title('Outdoor Temperature');

%% 14. FIGURE 4 - COMPUTATION TIME

figure('Name','Phase 4 - Computation Time');

plot(optimization_times,'LineWidth',1);

grid on;

xlabel('MPC optimization call');

ylabel('Computation time [s]');

title('Hybrid MPC - Computation Time');

%% 15. FIGURE 5 - CONTROLLER COMPARISON

% Previous Phase 3B simulation results
baseline_energy = [45.276 45.314 45.829];

baseline_RMSE = [0.5808 0.3500 0.3758];

baseline_switches = [7.857 13.143 12.286];

% Add Hybrid MPC results
all_energy = [baseline_energy energy_per_day];

all_RMSE = [baseline_RMSE RMSE];

all_switches = [baseline_switches switches_per_day];

labels = { ...
    'Conventional', ...
    'Optimal Fixed', ...
    'Adaptive', ...
    'Hybrid MPC'};

figure('Name','Phase 4 - Controller Comparison');

subplot(3,1,1);

bar(all_energy);

set(gca,'XTick',1:4,'XTickLabel',labels);

ylabel('Energy [kWh/day]');

title('Average Daily Energy Consumption');

grid on;

subplot(3,1,2);

bar(all_RMSE);

set(gca,'XTick',1:4,'XTickLabel',labels);

ylabel('RMSE [degC]');

title('Temperature Tracking Error');

grid on;

subplot(3,1,3);

bar(all_switches);

set(gca,'XTick',1:4,'XTickLabel',labels);

ylabel('Switching events/day');

title('Average Daily Switching Frequency');

grid on;

%% 16. FIGURE 6 - NORMALIZED OBJECTIVE

J_previous = [0.9939 0.8837 0.8869];

J_all = [J_previous J];

figure('Name','Phase 4 - Objective Comparison');

bar(J_all);

set(gca,'XTick',1:4,'XTickLabel',labels);

ylabel('Normalized objective');

title('Weighted Objective Comparison');

grid on;

%% 17. CREATE SUMMARY TABLE

Summary = table( ...
    string(labels(:)), ...
    all_energy(:), ...
    all_RMSE(:), ...
    all_switches(:), ...
    J_all(:), ...
    'VariableNames', ...
    {'Controller','Energy_kWh_day', ...
     'RMSE_degC','Switches_day','Cost'});

fprintf('\n=== FOUR-CONTROLLER SUMMARY ===\n');

disp(Summary);

%% 18. SAVE RESULTS

MPCResults = struct();

MPCResults.time = time_eval;
MPCResults.time_control = time_control;

MPCResults.T = T_plot;
MPCResults.u = u_eval;
MPCResults.T_out = T_out_eval;

MPCResults.energy_total = energy_total;
MPCResults.energy_per_day = energy_per_day;

MPCResults.MSE = MSE;
MPCResults.RMSE = RMSE;
MPCResults.MAE = MAE;

MPCResults.switches = switches;
MPCResults.switches_per_day = switches_per_day;

MPCResults.comfort_hours_per_day = ...
    comfort_hours_per_day;

MPCResults.duty_cycle = duty_cycle;

MPCResults.J = J;

MPCResults.optimization_times = ...
    optimization_times;

MPCResults.optimization_costs = ...
    optimization_costs;

MPCResults.total_runtime = total_runtime;

save('phase4_mpc_results.mat', ...
    'MPCResults','p','mpc','Summary');

writetable(Summary,'phase4_mpc_summary.csv');

fprintf('\nResults saved successfully.\n');

%% =========================================================
% LOCAL FUNCTION - BINARY MPC OPTIMIZATION
%% =========================================================

function [u_opt,J_best] = solve_binary_mpc( ...
    T0,u_previous,T_forecast,sequences,p,mpc)

    nSequences = size(sequences,1);

    J_best = inf;

    u_opt = u_previous;

    % Evaluate all candidate switching sequences
    for s = 1:nSequences

        sequence = sequences(s,:);

        T_pred = T0;

        u_prev = u_previous;

        J_candidate = 0;

        for j = 1:mpc.Np

            u_candidate = sequence(j);

            % Predict next indoor temperature
            T_pred = ...
                mpc.a*T_pred ...
                +(1-mpc.a)*T_forecast(j) ...
                +mpc.b*u_candidate;

            % Temperature tracking penalty
            J_T = ...
                ((T_pred-p.T_ref)/mpc.error_scale)^2;

            % Energy penalty
            E_step = ...
                p.P_electric*u_candidate*mpc.dt/3.6e6;

            J_E = E_step/mpc.energy_scale;

            % Switching penalty
            J_S = abs(u_candidate-u_prev);

            % Comfort violation penalty
            violation = max( ...
                [p.T_min-T_pred, ...
                 T_pred-p.T_max,0]);

            J_V = ...
                (violation/mpc.error_scale)^2;

            % Weighted objective
            J_candidate = J_candidate ...
                +mpc.wT*J_T ...
                +mpc.wE*J_E ...
                +mpc.wS*J_S ...
                +mpc.wV*J_V;

            u_prev = u_candidate;

        end

        % Select sequence with minimum cost
        if J_candidate<J_best

            J_best = J_candidate;

            % Apply only first optimal action
            u_opt = sequence(1);

        end

    end

end

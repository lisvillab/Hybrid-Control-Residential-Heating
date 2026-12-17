
%% =========================================================
% EECS 563 - Phase 3B
% ONLINE ADAPTIVE HYSTERESIS CONTROL
%
% Controllers:
% 1. Conventional fixed hysteresis
% 2. Optimal fixed hysteresis
% 3. Adaptive hysteresis using Phase 3A lookup table
%
% Simulation:
% 1-day warm-up + 7-day evaluation
%
% No Optimization Toolbox required
%% =========================================================

clear; clc; close all;

%% 1. Load Phase 3A lookup table

if ~isfile('phase3_lookup_table.mat')
    error(['Lookup table not found. ', ...
        'Run phase3_adaptive_lookup.m first.']);
end

data = load('phase3_lookup_table.mat');

T_lookup = data.T_out_scenarios(:);
low_lookup = data.lookup_low(:);
high_lookup = data.lookup_high(:);

% Sort lookup table
[T_lookup, idx] = sort(T_lookup);

low_lookup = low_lookup(idx);
high_lookup = high_lookup(idx);

% Validate lookup table
assert(all(isfinite(T_lookup)), ...
    'Outdoor temperature values must be finite.');

assert(all(isfinite(low_lookup)) && ...
       all(isfinite(high_lookup)), ...
    'Lookup thresholds must be finite.');

assert(all(diff(T_lookup) > 0), ...
    'Lookup temperatures must be unique.');

assert(all(low_lookup < high_lookup), ...
    'Lower thresholds must be below upper thresholds.');

fprintf('=== PHASE 3A LOOKUP TABLE ===\n');

for i = 1:numel(T_lookup)

    fprintf(['Outdoor: %6.1f degC | ', ...
        'Low: %.2f | High: %.2f\n'], ...
        T_lookup(i),low_lookup(i),high_lookup(i));

end

%% 2. Thermal model parameters

p.R = 0.01;                 % Thermal resistance [degC/W]
p.C = 1e7;                  % Thermal capacitance [J/degC]

p.P_heater = 4000;          % Heater thermal power [W]
p.P_electric = 4000;        % Electrical power [W]

p.dt = 60;                  % Sampling interval [s]

p.warmup_days = 1;
p.sim_days = 7;

p.total_days = p.warmup_days + p.sim_days;

p.T_initial = 21;           % Initial temperature [degC]
p.T_ref = 21;               % Reference temperature [degC]

p.T_comfort_min = 20;
p.T_comfort_max = 22;

%% 3. Simulation time vector

total_seconds = p.total_days*24*3600;

t = 0:p.dt:total_seconds;

N = numel(t);

time_hours = t/3600;
time_days = t/(24*3600);

%% 4. Time-varying outdoor temperature

% Daily sinusoidal weather profile
% Mean = 2 degC
% Amplitude = 8 degC
% Range = [-6,10] degC

T_out = 2 + 8*sin(2*pi*time_hours/24);

fprintf('\n=== WEATHER PROFILE ===\n');

fprintf('Minimum outdoor temperature: %.2f degC\n', ...
    min(T_out));

fprintf('Maximum outdoor temperature: %.2f degC\n', ...
    max(T_out));

%% 5. Define controllers

% Controller 1: Conventional hysteresis
controllers(1).name = 'Conventional';
controllers(1).type = 'fixed';
controllers(1).T_low = 20;
controllers(1).T_high = 22;

% Controller 2: Optimal fixed hysteresis
controllers(2).name = 'Optimal Fixed';
controllers(2).type = 'fixed';
controllers(2).T_low = 20.4;
controllers(2).T_high = 21.6;

% Controller 3: Adaptive hysteresis
controllers(3).name = 'Adaptive';
controllers(3).type = 'adaptive';
controllers(3).T_low = NaN;
controllers(3).T_high = NaN;

nControllers = numel(controllers);

%% 6. Simulate all controllers

results = cell(1,nControllers);

for c = 1:nControllers

    fprintf('\nSimulating %s controller...\n', ...
        controllers(c).name);

    results{c} = simulate_controller( ...
        controllers(c),T_out,t,p, ...
        T_lookup,low_lookup,high_lookup);

end

%% 7. Print performance metrics

fprintf('\n========================================\n');
fprintf('PHASE 3B - PERFORMANCE COMPARISON\n');
fprintf('========================================\n');

fprintf('Evaluation: %d days\n',p.sim_days);
fprintf('Warm-up: %d day(s)\n',p.warmup_days);

for c = 1:nControllers

    r = results{c};

    fprintf('\n--- %s ---\n',controllers(c).name);

    fprintf('Energy: %.3f kWh/day\n', ...
        r.energy_per_day);

    fprintf('RMSE: %.4f degC\n',r.RMSE);

    fprintf('MAE: %.4f degC\n',r.MAE);

    fprintf('MSE: %.4f degC^2\n',r.MSE);

    fprintf('Switching: %.3f events/day\n', ...
        r.switches_per_day);

    fprintf('Comfort violation: %.4f h/day\n', ...
        r.comfort_hours_per_day);

    fprintf('Heater duty cycle: %.2f %%\n', ...
        r.duty_cycle);

    fprintf('Minimum indoor temperature: %.3f degC\n', ...
        r.T_min);

    fprintf('Maximum indoor temperature: %.3f degC\n', ...
        r.T_max);

end

%% 8. Calculate normalized objective

% Same reference scales as Phase 3A
E_ref = 47.5143;
MSE_ref = 0.3380;
S_ref = 7.3571;

% Optimization weights
wE = 0.4;
wT = 0.4;
wS = 0.2;

J = zeros(1,nControllers);

for c = 1:nControllers

    r = results{c};

    J(c) = ...
        wE*(r.energy_per_day/E_ref) ...
      + wT*(r.MSE/MSE_ref) ...
      + wS*(r.switches_per_day/S_ref);

    results{c}.J = J(c);

end

fprintf('\n=== NORMALIZED OBJECTIVE ===\n');

for c = 1:nControllers

    fprintf('%s: J = %.4f\n', ...
        controllers(c).name,J(c));

end

%% 9. Adaptive vs optimal fixed comparison

fixed = results{2};
adaptive = results{3};

energy_change = 100 * ...
    (adaptive.energy_per_day/fixed.energy_per_day-1);

rmse_change = 100 * ...
    (adaptive.RMSE/fixed.RMSE-1);

switch_change = 100 * ...
    (adaptive.switches_per_day/ ...
     fixed.switches_per_day-1);

cost_change = 100 * ...
    (adaptive.J/fixed.J-1);

fprintf('\n=== ADAPTIVE VS OPTIMAL FIXED ===\n');

fprintf('Energy change: %.2f %%\n',energy_change);
fprintf('RMSE change: %.2f %%\n',rmse_change);
fprintf('Switching change: %.2f %%\n',switch_change);
fprintf('Objective change: %.2f %%\n',cost_change);

fprintf(['Negative percentages indicate reductions ', ...
    'relative to optimal fixed.\n']);

%% 10. Figure 1 - Outdoor temperature

figure('Name','Phase 3B - Outdoor Temperature');

plot(time_days,T_out,'LineWidth',1.5);

grid on;

xlabel('Simulation time [days]');
ylabel('Outdoor temperature [degC]');

title('Time-Varying Outdoor Temperature');

xline(p.warmup_days,'k--','Evaluation begins');

%% 11. Figure 2 - Indoor temperature comparison

figure('Name','Phase 3B - Indoor Temperature');

hold on;

plot(results{1}.time,results{1}.T, ...
    'k--','LineWidth',1);

plot(results{2}.time,results{2}.T, ...
    'b','LineWidth',1.2);

plot(results{3}.time,results{3}.T, ...
    'r','LineWidth',1.2);

yline(p.T_comfort_min,'k:');
yline(p.T_comfort_max,'k:');

grid on;

xlabel('Evaluation time [days]');
ylabel('Indoor temperature [degC]');

title('Indoor Temperature - Controller Comparison');

legend('Conventional','Optimal Fixed','Adaptive', ...
    'Location','best');

%% 12. Figure 3 - Adaptive thresholds
% CORRECTED: Match time vector to threshold vector lengths

figure('Name','Phase 3B - Adaptive Thresholds');

r = results{3};

% Thresholds are defined for N-1 control intervals.
% Temperature and time vectors contain N samples.
% Therefore, exclude the final time point.

time_thresholds = r.time(1:end-1);

% Verify dimensions before plotting
assert(numel(time_thresholds) == ...
       numel(r.T_low_trace), ...
    'Time and lower-threshold vectors have different lengths.');

assert(numel(time_thresholds) == ...
       numel(r.T_high_trace), ...
    'Time and upper-threshold vectors have different lengths.');

plot(time_thresholds,r.T_low_trace,'b', ...
    'LineWidth',1.4);

hold on;

plot(time_thresholds,r.T_high_trace,'r', ...
    'LineWidth',1.4);

yline(p.T_ref,'k--','Reference');

grid on;

xlabel('Evaluation time [days]');
ylabel('Threshold [degC]');

title('Online Adaptive Hysteresis Thresholds');

legend('Lower threshold','Upper threshold', ...
    'Reference','Location','best');

%% 13. Figure 4 - Performance comparison

energy_values = zeros(1,nControllers);
switch_values = zeros(1,nControllers);
rmse_values = zeros(1,nControllers);

for c = 1:nControllers

    energy_values(c) = results{c}.energy_per_day;
    switch_values(c) = results{c}.switches_per_day;
    rmse_values(c) = results{c}.RMSE;

end

labels = {'Conventional','Optimal Fixed','Adaptive'};

figure('Name','Phase 3B - Performance Comparison');

subplot(3,1,1);

bar(energy_values);

set(gca,'XTick',1:3,'XTickLabel',labels);

ylabel('Energy [kWh/day]');
title('Average Daily Energy Consumption');

grid on;

subplot(3,1,2);

bar(rmse_values);

set(gca,'XTick',1:3,'XTickLabel',labels);

ylabel('RMSE [degC]');
title('Temperature Tracking Error');

grid on;

subplot(3,1,3);

bar(switch_values);

set(gca,'XTick',1:3,'XTickLabel',labels);

ylabel('Switches/day');
title('Average Daily Switching Frequency');

grid on;

%% 14. Figure 5 - Normalized objective

figure('Name','Phase 3B - Objective Comparison');

bar(J);

set(gca,'XTick',1:3,'XTickLabel',labels);

ylabel('Normalized cost');
title('Weighted Objective Comparison');

grid on;

%% 15. Create summary table

Summary = table( ...
    string(labels(:)), ...
    energy_values(:), ...
    rmse_values(:), ...
    switch_values(:), ...
    J(:), ...
    'VariableNames', ...
    {'Controller','Energy_kWh_day', ...
     'RMSE_degC','Switches_day','Cost'});

disp(' ');
disp('=== SUMMARY TABLE ===');

disp(Summary);

%% 16. Save results

save('phase3_online_results.mat', ...
    'results','controllers','p','T_out','t', ...
    'Summary','J');

writetable(Summary,'phase3_online_summary.csv');

fprintf('\nPhase 3B results saved successfully.\n');

%% =========================================================
% LOCAL FUNCTION - SIMULATE CONTROLLER
%% =========================================================

function r = simulate_controller( ...
    controller,T_out,t,p, ...
    T_lookup,low_lookup,high_lookup)

    N = numel(t);

    T = zeros(1,N);
    u = zeros(1,N-1);

    T_low_trace = zeros(1,N-1);
    T_high_trace = zeros(1,N-1);

    T(1) = p.T_initial;

    heater_state = 0;

    %% Simulate controller

    for k = 1:N-1

        % Determine switching thresholds
        if strcmp(controller.type,'fixed')

            T_low = controller.T_low;
            T_high = controller.T_high;

        else

            % Clamp outdoor temperature to lookup range
            T_query = min(max(T_out(k), ...
                min(T_lookup)),max(T_lookup));

            % Linear interpolation
            T_low = interp1( ...
                T_lookup,low_lookup,T_query,'linear');

            T_high = interp1( ...
                T_lookup,high_lookup,T_query,'linear');

        end

        T_low_trace(k) = T_low;
        T_high_trace(k) = T_high;

        % Hysteresis switching logic
        if T(k) <= T_low

            heater_state = 1;

        elseif T(k) >= T_high

            heater_state = 0;

        end

        u(k) = heater_state;

        % Thermal dynamics (Forward Euler)
        dTdt = (T_out(k)-T(k))/(p.R*p.C) ...
             + (p.P_heater/p.C)*heater_state;

        T(k+1) = T(k)+p.dt*dTdt;

    end

    %% Extract evaluation period

    warmup_steps = round( ...
        p.warmup_days*24*3600/p.dt);

    first_eval = warmup_steps+1;

    T_eval = T(first_eval:end-1);
    T_plot = T(first_eval:end);

    u_eval = u(first_eval:end);

    low_eval = T_low_trace(first_eval:end);
    high_eval = T_high_trace(first_eval:end);

    time_eval = ...
        (t(first_eval:end)-t(first_eval))/(24*3600);

    %% Energy metrics

    energy_total = ...
        sum(u_eval)*p.P_electric*p.dt/3.6e6;

    energy_per_day = energy_total/p.sim_days;

    %% Temperature metrics

    error_T = T_eval-p.T_ref;

    MSE = mean(error_T.^2);
    RMSE = sqrt(MSE);
    MAE = mean(abs(error_T));

    %% Switching events

    if first_eval > 1
        previous_state = u(first_eval-1);
    else
        previous_state = 0;
    end

    switches = sum(abs(diff( ...
        [previous_state,u_eval])));

    switches_per_day = switches/p.sim_days;

    %% Comfort violations

    violations = ...
        (T_eval < p.T_comfort_min) | ...
        (T_eval > p.T_comfort_max);

    comfort_hours = ...
        sum(violations)*p.dt/3600;

    comfort_hours_per_day = ...
        comfort_hours/p.sim_days;

    %% Return simulation results

    r.time = time_eval;
    r.T = T_plot;
    r.u = u_eval;

    r.T_low_trace = low_eval;
    r.T_high_trace = high_eval;

    r.energy_total = energy_total;
    r.energy_per_day = energy_per_day;

    r.MSE = MSE;
    r.RMSE = RMSE;
    r.MAE = MAE;

    r.switches = switches;
    r.switches_per_day = switches_per_day;

    r.comfort_hours = comfort_hours;
    r.comfort_hours_per_day = comfort_hours_per_day;

    r.duty_cycle = 100*mean(u_eval);

    r.T_min = min(T_plot);
    r.T_max = max(T_plot);

end

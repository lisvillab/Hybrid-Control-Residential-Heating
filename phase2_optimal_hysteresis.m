
%% EECS 563 - Phase 2
% Optimal Fixed-Hysteresis Control
% Seven-day, multi-scenario optimization
% Grid search - no Optimization Toolbox required

clear; clc; close all;

%% 1. Thermal model parameters

p.R = 0.01;                 % Thermal resistance [degC/W]
p.C = 1e7;                  % Thermal capacitance [J/degC]

p.P_heater = 4000;          % Heater thermal power [W]
p.P_electric = 4000;        % Electrical power [W]

p.dt = 60;                  % Sampling interval [s]

p.sim_days = 7;             % Evaluation duration [days]
p.warmup_days = 1;          % Warm-up duration [days]

p.sim_hours = 24 * ...
    (p.sim_days + p.warmup_days);

p.T_initial = 21;           % Initial temperature [degC]
p.T_ref = 21;               % Reference temperature [degC]

% Comfort limits
p.T_comfort_min = 20;
p.T_comfort_max = 22;

% Outdoor temperature scenarios
T_out_scenarios = [-10, 0, 5, 10];

nScenarios = numel(T_out_scenarios);

% Equal scenario weights
scenario_weights = ones(1,nScenarios) / nScenarios;

%% 2. Optimization weights

wE = 0.4;
wT = 0.4;
wS = 0.2;

%% 3. Conventional baseline

T_low_base = 20;
T_high_base = 22;

baseline = cell(1,nScenarios);

for s = 1:nScenarios

    baseline{s} = simulate_thermostat_7days( ...
        T_low_base, ...
        T_high_base, ...
        T_out_scenarios(s), ...
        p);

end

% Baseline performance metrics
E_base = zeros(1,nScenarios);
MSE_base = zeros(1,nScenarios);
S_base = zeros(1,nScenarios);

for s = 1:nScenarios

    E_base(s) = baseline{s}.energy_per_day;
    MSE_base(s) = baseline{s}.MSE;
    S_base(s) = baseline{s}.switches_per_day;

end

% Normalization references
E_ref = sum(scenario_weights .* E_base);
MSE_ref = sum(scenario_weights .* MSE_base);
S_ref = sum(scenario_weights .* S_base);

E_ref = max(E_ref,1e-9);
MSE_ref = max(MSE_ref,1e-9);
S_ref = max(S_ref,1e-9);

fprintf('\n=== SEVEN-DAY BASELINE ===\n');
fprintf('Evaluation duration: %d days\n',p.sim_days);
fprintf('Warm-up duration: %d day(s)\n',p.warmup_days);

fprintf('Baseline thresholds: %.2f / %.2f degC\n', ...
    T_low_base,T_high_base);

fprintf('Average daily energy: %.4f kWh/day\n',E_ref);
fprintf('Average MSE: %.4f degC^2\n',MSE_ref);
fprintf('Average switching: %.4f events/day\n',S_ref);

%% 4. Candidate thresholds

T_low_candidates = 20:0.1:20.9;
T_high_candidates = 21.1:0.1:22;

minimum_band = 0.2;

% Numerical tolerance for sampled comfort constraints
comfort_tolerance = 0.03;

J_grid = NaN( ...
    length(T_low_candidates), ...
    length(T_high_candidates));

best_J = inf;
best_low = NaN;
best_high = NaN;

%% 5. Grid-search optimization

fprintf('\nRunning seven-day grid search...\n');

tic;

for i = 1:length(T_low_candidates)

    for j = 1:length(T_high_candidates)

        T_low = T_low_candidates(i);
        T_high = T_high_candidates(j);

        % Minimum hysteresis width
        if T_high - T_low < minimum_band - 1e-9
            continue;
        end

        E_values = zeros(1,nScenarios);
        MSE_values = zeros(1,nScenarios);
        S_values = zeros(1,nScenarios);

        feasible = true;

        for s = 1:nScenarios

            r = simulate_thermostat_7days( ...
                T_low, ...
                T_high, ...
                T_out_scenarios(s), ...
                p);

            E_values(s) = r.energy_per_day;
            MSE_values(s) = r.MSE;
            S_values(s) = r.switches_per_day;

            % Check sampled temperature trajectory
            % during the evaluation period only
            if r.min_temperature < ...
                    p.T_comfort_min-comfort_tolerance || ...
               r.max_temperature > ...
                    p.T_comfort_max+comfort_tolerance

                feasible = false;
                break;

            end

        end

        if ~feasible
            continue;
        end

        % Weighted averages
        E_avg = sum(scenario_weights .* E_values);
        MSE_avg = sum(scenario_weights .* MSE_values);
        S_avg = sum(scenario_weights .* S_values);

        % Normalized objective
        J = wE*(E_avg/E_ref) ...
          + wT*(MSE_avg/MSE_ref) ...
          + wS*(S_avg/S_ref);

        J_grid(i,j) = J;

        if J < best_J

            best_J = J;
            best_low = T_low;
            best_high = T_high;

        end

    end

end

optimization_time = toc;

%% 6. Display optimal thresholds

if isnan(best_low)
    error('No feasible threshold pair was found.');
end

fprintf('\n=== OPTIMAL FIXED HYSTERESIS ===\n');

fprintf('Optimal lower threshold: %.2f degC\n',best_low);
fprintf('Optimal upper threshold: %.2f degC\n',best_high);

fprintf('Optimal dead-band: %.2f degC\n', ...
    best_high-best_low);

fprintf('Optimal normalized cost: %.4f\n',best_J);

fprintf('Cost reduction: %.2f %%\n', ...
    100*(1-best_J));

fprintf('Optimization time: %.2f seconds\n', ...
    optimization_time);

%% 7. Evaluate optimized controller

optimal = cell(1,nScenarios);

for s = 1:nScenarios

    optimal{s} = simulate_thermostat_7days( ...
        best_low, ...
        best_high, ...
        T_out_scenarios(s), ...
        p);

end

%% 8. Performance comparison

fprintf('\n=== SEVEN-DAY PERFORMANCE COMPARISON ===\n');

E_opt = zeros(1,nScenarios);
S_opt = zeros(1,nScenarios);

for s = 1:nScenarios

    b = baseline{s};
    o = optimal{s};

    E_opt(s) = o.energy_per_day;
    S_opt(s) = o.switches_per_day;

    fprintf('\nOutdoor temperature: %.1f degC\n', ...
        T_out_scenarios(s));

    fprintf('Daily energy: %.3f -> %.3f kWh/day\n', ...
        b.energy_per_day,o.energy_per_day);

    fprintf('RMSE: %.4f -> %.4f degC\n', ...
        b.RMSE,o.RMSE);

    fprintf('Switching: %.3f -> %.3f events/day\n', ...
        b.switches_per_day,o.switches_per_day);

    fprintf('Comfort violation: %.3f -> %.3f h/day\n', ...
        b.comfort_hours_per_day, ...
        o.comfort_hours_per_day);

end

%% 9. Summary metrics

E_opt_avg = sum(scenario_weights .* E_opt);
S_opt_avg = sum(scenario_weights .* S_opt);

RMSE_base_avg = 0;
RMSE_opt_avg = 0;

for s = 1:nScenarios

    RMSE_base_avg = RMSE_base_avg + ...
        scenario_weights(s)*baseline{s}.RMSE;

    RMSE_opt_avg = RMSE_opt_avg + ...
        scenario_weights(s)*optimal{s}.RMSE;

end

fprintf('\n=== AVERAGE PERFORMANCE ===\n');

fprintf('Daily energy: %.3f -> %.3f kWh/day\n', ...
    E_ref,E_opt_avg);

fprintf('Average RMSE: %.4f -> %.4f degC\n', ...
    RMSE_base_avg,RMSE_opt_avg);

fprintf('Daily switching: %.3f -> %.3f events/day\n', ...
    S_ref,S_opt_avg);

%% 10. Figure 1 - Optimization cost surface

figure('Name','7-Day Optimization Cost Surface');

imagesc(T_high_candidates,T_low_candidates,J_grid);
set(gca,'YDir','normal');

colorbar;

xlabel('Upper threshold [degC]');
ylabel('Lower threshold [degC]');

title('Seven-Day Normalized Cost Function');

hold on;

plot(best_high,best_low,'rp', ...
    'MarkerSize',15, ...
    'MarkerFaceColor','r');

hold off;

%% 11. Figure 2 - Temperature comparison

figure('Name','7-Day Temperature Comparison');

for s = 1:nScenarios

    subplot(2,2,s);

    b = baseline{s};
    o = optimal{s};

    plot(b.time,b.T,'k--','LineWidth',1);
    hold on;

    plot(o.time,o.T,'b','LineWidth',1.2);

    yline(p.T_comfort_min,'r:');
    yline(p.T_comfort_max,'r:');

    grid on;

    xlabel('Evaluation time [days]');
    ylabel('Indoor temperature [degC]');

    title(sprintf('Outdoor T = %.1f degC', ...
        T_out_scenarios(s)));

    legend('Baseline','Optimized', ...
        'Location','best');

end

%% 12. Figure 3 - Energy comparison

figure('Name','7-Day Performance Comparison');

subplot(2,1,1);

bar(T_out_scenarios,[E_base(:),E_opt(:)]);

grid on;

xlabel('Outdoor temperature [degC]');
ylabel('Daily energy [kWh/day]');

legend('Baseline','Optimized');
title('Average Daily Energy Consumption');

subplot(2,1,2);

bar(T_out_scenarios,[S_base(:),S_opt(:)]);

grid on;

xlabel('Outdoor temperature [degC]');
ylabel('Switching events/day');

legend('Baseline','Optimized');
title('Average Daily Switching Frequency');

%% 13. Save results

save('phase2_results_7days.mat', ...
    'p','T_out_scenarios', ...
    'baseline','optimal', ...
    'best_low','best_high','best_J', ...
    'J_grid','optimization_time');

fprintf('\nResults saved to phase2_results_7days.mat\n');

%% ======================================================
% LOCAL FUNCTION
% ======================================================

function r = simulate_thermostat_7days( ...
    T_low,T_high,T_out,p)

    dt = p.dt;

    % Total duration includes warm-up and evaluation
    t = 0:dt:p.sim_hours*3600;
    N = numel(t);

    T = zeros(1,N);
    u = zeros(1,N-1);

    T(1) = p.T_initial;

    heater_state = 0;

    %% Simulate complete thermal trajectory

    for k = 1:N-1

        % Fixed-hysteresis controller
        if T(k) <= T_low
            heater_state = 1;

        elseif T(k) >= T_high
            heater_state = 0;
        end

        u(k) = heater_state;

        % Thermal model: Forward Euler
        dTdt = (T_out-T(k))/(p.R*p.C) ...
             + (p.P_heater/p.C)*heater_state;

        T(k+1) = T(k)+dt*dTdt;

    end

    %% Select evaluation period

    warmup_steps = round( ...
        p.warmup_days*24*3600/dt);

    first_eval = warmup_steps+1;

    % Control intervals in the evaluation window
    u_eval = u(first_eval:end);

    % Temperature at the start of each interval
    T_eval = T(first_eval:end-1);

    % Temperature trajectory including final state
    T_plot = T(first_eval:end);

    % Evaluation time in days
    time_eval = ...
        (t(first_eval:end)-t(first_eval))/(24*3600);

    %% Energy consumption

    energy_total = ...
        sum(u_eval)*p.P_electric*dt/3.6e6;

    energy_per_day = energy_total/p.sim_days;

    %% Temperature regulation

    temperature_error = T_eval-p.T_ref;

    MSE = mean(temperature_error.^2);
    RMSE = sqrt(MSE);
    MAE = mean(abs(temperature_error));

    %% Switching events

    % Count transitions during evaluation.
    % Include transition at the first evaluation
    % instant relative to the preceding state.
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

    comfort_hours = sum(violations)*dt/3600;

    comfort_hours_per_day = ...
        comfort_hours/p.sim_days;

    %% Return results

    r.time = time_eval;
    r.T = T_plot;
    r.u = u_eval;

    r.energy = energy_total;
    r.energy_per_day = energy_per_day;

    r.MSE = MSE;
    r.RMSE = RMSE;
    r.MAE = MAE;

    r.switches = switches;
    r.switches_per_day = switches_per_day;

    r.comfort_hours = comfort_hours;
    r.comfort_hours_per_day = comfort_hours_per_day;

    r.min_temperature = min(T_plot);
    r.max_temperature = max(T_plot);

    r.duty_cycle = 100*mean(u_eval);

end

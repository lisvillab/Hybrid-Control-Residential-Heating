
%% EECS 563 - Phase 3A
% Adaptive Hysteresis: Offline Lookup Table
clear; clc; close all;

%% 1. Model parameters
p.R = 0.01;                 % degC/W
p.C = 1e7;                  % J/degC
p.P_heater = 4000;          % W
p.P_electric = 4000;        % W
p.dt = 60;                  % seconds
p.sim_days = 7;
p.warmup_days = 1;
p.T_initial = 21;
p.T_ref = 21;
p.T_comfort_min = 20;
p.T_comfort_max = 22;

T_out_scenarios = [-10 0 5 10];

%% 2. Cost function parameters
wE = 0.4;
wT = 0.4;
wS = 0.2;

% Common Phase 2 baseline normalization
E_ref = 47.5143;       % kWh/day
MSE_ref = 0.3380;      % degC^2
S_ref = 7.3571;        % switches/day

%% 3. Candidate thresholds
T_low_candidates = 20:0.1:20.9;
T_high_candidates = 21.1:0.1:22;

minimum_band = 0.2;
comfort_tolerance = 0.03;

nScenarios = numel(T_out_scenarios);

lookup_low = NaN(1,nScenarios);
lookup_high = NaN(1,nScenarios);
lookup_cost = NaN(1,nScenarios);

%% 4. Optimize each outdoor temperature
fprintf('=== ADAPTIVE HYSTERESIS LOOKUP TABLE ===\n');

for s = 1:nScenarios

    T_out = T_out_scenarios(s);
    best_J = inf;

    for i = 1:numel(T_low_candidates)
        for j = 1:numel(T_high_candidates)

            T_low = T_low_candidates(i);
            T_high = T_high_candidates(j);

            if T_high-T_low < minimum_band-1e-9
                continue;
            end

            r = simulate_hysteresis( ...
                T_low,T_high,T_out,p);

            % Check comfort feasibility
            if r.T_min < p.T_comfort_min ...
                    - comfort_tolerance || ...
               r.T_max > p.T_comfort_max ...
                    + comfort_tolerance
                continue;
            end

            J = wE*(r.energy_per_day/E_ref) ...
              + wT*(r.MSE/MSE_ref) ...
              + wS*(r.switches_per_day/S_ref);

            if J < best_J
                best_J = J;
                lookup_low(s) = T_low;
                lookup_high(s) = T_high;
                lookup_cost(s) = J;
            end

        end
    end

    fprintf(['T_out = %6.1f degC | ', ...
             'Low = %.2f | High = %.2f | J = %.4f\n'], ...
        T_out,lookup_low(s),lookup_high(s),lookup_cost(s));
end

%% 5. Display lookup table
LookupTable = table( ...
    T_out_scenarios(:), ...
    lookup_low(:), ...
    lookup_high(:), ...
    lookup_cost(:), ...
    'VariableNames', ...
    {'OutdoorTemp','LowerThreshold', ...
     'UpperThreshold','NormalizedCost'});

disp(LookupTable);

%% 6. Plot threshold adaptation
figure('Name','Adaptive Hysteresis Lookup Table');

plot(T_out_scenarios,lookup_low,'bo-', ...
    'LineWidth',1.5,'MarkerFaceColor','b');
hold on;

plot(T_out_scenarios,lookup_high,'rs-', ...
    'LineWidth',1.5,'MarkerFaceColor','r');

yline(21,'k--','Reference');

grid on;
xlabel('Outdoor temperature [degC]');
ylabel('Switching threshold [degC]');
legend('Lower threshold','Upper threshold', ...
       'Reference','Location','best');
title('Optimal Thresholds vs Outdoor Temperature');

%% 7. Save results
save('phase3_lookup_table.mat', ...
    'LookupTable','T_out_scenarios', ...
    'lookup_low','lookup_high','lookup_cost','p');

writetable(LookupTable,'phase3_lookup_table.csv');

fprintf('\nLookup table saved successfully.\n');

%% =====================================================
% LOCAL SIMULATION FUNCTION
% =====================================================

function r = simulate_hysteresis(T_low,T_high,T_out,p)

    dt = p.dt;
    total_days = p.sim_days+p.warmup_days;
    N = round(total_days*24*3600/dt)+1;

    T = zeros(1,N);
    u = zeros(1,N-1);

    T(1) = p.T_initial;
    state = 0;

    for k = 1:N-1

        if T(k) <= T_low
            state = 1;
        elseif T(k) >= T_high
            state = 0;
        end

        u(k) = state;

        dTdt = (T_out-T(k))/(p.R*p.C) ...
             + (p.P_heater/p.C)*state;

        T(k+1) = T(k)+dt*dTdt;
    end

    warmup_steps = round(p.warmup_days*24*3600/dt);
    first_eval = warmup_steps+1;

    T_eval = T(first_eval:end-1);
    T_full = T(first_eval:end);
    u_eval = u(first_eval:end);

    % Energy per day
    r.energy_per_day = ...
        sum(u_eval)*p.P_electric*dt/3.6e6/p.sim_days;

    % Temperature tracking
    r.MSE = mean((T_eval-p.T_ref).^2);
    r.RMSE = sqrt(r.MSE);

    % Switching events per day
    if first_eval > 1
        previous_state = u(first_eval-1);
    else
        previous_state = 0;
    end

    r.switches_per_day = ...
        sum(abs(diff([previous_state,u_eval]))) ...
        /p.sim_days;

    % Temperature limits
    r.T_min = min(T_full);
    r.T_max = max(T_full);
end

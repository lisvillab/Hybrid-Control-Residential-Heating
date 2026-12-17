%% EECS 563 - PHASE 4C: OBJECTIVE ALIGNMENT
% Standalone; preserves Phase 4B plant, forecast and evaluation.
clear; clc; close all;
%% 1. Plant and evaluation settings (identical to Phase 4)
p.R = 0.01;                 % degC/W
p.C = 1e7;                  % J/degC
p.P_heater = 4000;          % W thermal
p.P_electric = 4000;        % W electrical
p.dt = 60;                  % seconds
p.dt_mpc = 600;             % seconds
p.T_initial = 21;           % degC
p.T_ref = 21;               % degC
p.T_min = 20;               % degC
p.T_max = 22;               % degC
p.warmup_days = 1;
p.sim_days = 7;

% Same Phase 4 comparison objective. These are FIXED reference scales.
ref.E = 47.5143;            % kWh/day
ref.MSE = 0.3380;           % degC^2
ref.S = 7.3571;             % events/day
ref.wE = 0.4; ref.wT = 0.4; ref.wS = 0.2;

%% 2. Controlled experiments (no dwell constraint)
mpc.Np = 6;
mpc.dt = p.dt_mpc;
mpc.a = exp(-mpc.dt/(p.R*p.C));
mpc.b = p.R*p.P_heater*(1-mpc.a);
mpc.min_dwell_steps = 0;
steps_per_mpc = round(p.dt_mpc/p.dt);
t = 0:p.dt:((p.warmup_days+p.sim_days)*86400);
T_out = 2+8*sin(2*pi*t/86400);
sequences = make_binary_sequences(mpc.Np);
labels = {'Original MPC','Tuned MPC','Aligned Soft','Aligned Hard'};
configs = repmat(mpc,1,4);
for i=1:4
    configs(i).mode = i;
end
for i=1:4
    timer = tic;
    r = run_mpc(p,configs(i),t,T_out,sequences,steps_per_mpc,ref);
    r.runtime = toc(timer);
    runs(i) = r;
end
names = [{'Conventional','Optimal Fixed','Adaptive'},labels];
energy = [45.276 45.314 45.829 [runs.energy_per_day]];
rmse = [0.5808 0.3500 0.3758 [runs.RMSE]];
switches = [7.857 13.143 12.286 [runs.switches_per_day]];
J = ref.wE*energy/ref.E + ref.wT*rmse.^2/ref.MSE + ref.wS*switches/ref.S;
comfort = [NaN NaN NaN [runs.comfort_hours_per_day]];
Comparison = table(string(names(:)),energy(:),rmse(:),switches(:),comfort(:),J(:), ...
    'VariableNames',{'Controller','Energy_kWh_day','RMSE_degC','Switches_day','Comfort_h_day','NormalizedJ'});
disp(Comparison);
Diagnostics = table(string(labels(:)),[runs.minT]',[runs.maxT]',[runs.fallback_calls]',[runs.runtime]', ...
    'VariableNames',{'Controller','MinT_degC','MaxT_degC','FallbackCalls','Runtime_s'});
disp(Diagnostics);
figure('Name','Phase 4C - Temperature'); hold on;
for i=1:4
    plot(runs(i).time,runs(i).T,'DisplayName',labels{i});
end
yline(p.T_min,'r:','HandleVisibility','off'); yline(p.T_max,'r:','HandleVisibility','off');
yline(p.T_ref,'k--','HandleVisibility','off'); legend('Location','best'); grid on;
xlabel('Evaluation time [days]'); ylabel('Indoor temperature [degC]');
figure('Name','Phase 4C - Objective'); bar(J); grid on;
set(gca,'XTick',1:numel(names),'XTickLabel',names); xtickangle(25); ylabel('Normalized J');
figure('Name','Phase 4C - Performance');
metrics = {energy,rmse,switches,comfort};
units = {'kWh/day','RMSE [degC]','Switches/day','Comfort violations [h/day]'};
for i=1:4
    subplot(4,1,i); bar(metrics{i}); grid on; ylabel(units{i});
    set(gca,'XTick',1:numel(names),'XTickLabel',names); xtickangle(20);
end
writetable(Comparison,'phase4c_comparison.csv');
writetable(Diagnostics,'phase4c_diagnostics.csv');
save('phase4c_results.mat','runs','configs','Comparison','Diagnostics','p','ref');
function sequences = make_binary_sequences(Np)
    assert(Np>=1 && Np<=16 && Np==floor(Np), ...
        'Np must be an integer between 1 and 16.');
    sequences = zeros(2^Np,Np);
    for idx = 0:(2^Np-1)
        sequences(idx+1,:) = bitget(uint32(idx),Np:-1:1);
    end
end

function r = run_mpc(p,mpc,t,T_out,sequences,steps_per_mpc,ref)
    N = numel(t);
    T = zeros(1,N);
    u = zeros(1,N-1);
    T(1) = p.T_initial;
    heater_state = 0;
    % Number of completed MPC control intervals in current ON/OFF state.
    % Assume heater has been OFF long enough before simulation begins.
    elapsed_steps = max(1,mpc.min_dwell_steps);
    fallback = false(1,N-1);
    for k = 1:(N-1)
        if mod(k-1,steps_per_mpc)==0
            forecast = zeros(1,mpc.Np);
            for j = 1:mpc.Np
                future_time = t(k)+(j-1)*mpc.dt;
                forecast(j) = 2+8*sin(2*pi*future_time/(24*3600));
            end
            [new_state, fallback(k)] = solve_aligned(T(k),heater_state, ...
                forecast,sequences,p,mpc,ref);
            if new_state ~= heater_state
                heater_state = new_state;
                elapsed_steps = 0;
            end
        end
        u(k) = heater_state;
        dTdt = (T_out(k)-T(k))/(p.R*p.C) + ...
            (p.P_heater/p.C)*heater_state;
        T(k+1) = T(k)+p.dt*dTdt;
        % Increment only after a complete MPC control interval.
        if mod(k,steps_per_mpc)==0
            elapsed_steps = elapsed_steps+1;
        end
    end
    first_eval = round(p.warmup_days*24*3600/p.dt)+1;
    T_interval = T(first_eval:end-1);
    u_eval = u(first_eval:end);
    prev = u(first_eval-1);
    r.time = (t(first_eval:end)-t(first_eval))/(24*3600);
    r.time_u = r.time(1:end-1);
    r.T = T(first_eval:end);
    r.u = u_eval;
    assert(numel(r.time)==numel(r.T));
    assert(numel(r.time_u)==numel(r.u));
    r.energy_per_day = sum(u_eval)*p.P_electric*p.dt/ ...
        (3.6e6*p.sim_days);
    err = T_interval-p.T_ref;
    r.MSE = mean(err.^2);
    r.RMSE = sqrt(r.MSE);
    r.switches_per_day = sum(abs(diff([prev u_eval])))/p.sim_days;
    r.comfort_hours_per_day = sum(T_interval<p.T_min | ...
        T_interval>p.T_max)*p.dt/(3600*p.sim_days);
    r.fallback_calls = sum(fallback(first_eval:end));
    r.minT = min(T_interval);
    r.maxT = max(T_interval);
    r.J = ref.wE*(r.energy_per_day/ref.E) + ...
        ref.wT*(r.MSE/ref.MSE) + ...
        ref.wS*(r.switches_per_day/ref.S);
end

function [u_opt,fallback] = solve_aligned(T0,u_previous,forecast,sequences,p,mpc,ref)
    % Preserve original soft penalty in accumulated-cost units.
    % Aligned cost is multiplied by Np (same minimizer without penalty).
    alphaT = ref.wT/ref.MSE;
    alphaE = ref.wE*(p.P_electric/1000)*24/ref.E;
    alphaS = ref.wS*(86400/mpc.dt)/ref.S;
    best = inf; bestFallback = inf; bestFallbackCost = inf;
    u_opt = u_previous; fallbackAction = u_previous;
    for s=1:size(sequences,1)
        seq = sequences(s,:); T = T0; prev = u_previous;
        cost = 0; violationCost = 0; feasible = true;
        for j=1:mpc.Np
            u = seq(j);
            T = mpc.a*T+(1-mpc.a)*forecast(j)+mpc.b*u;
            e2 = (T-p.T_ref)^2;
            sw = abs(u-prev);
            v = max([p.T_min-T,T-p.T_max,0]);
            violationCost = violationCost+v^2;
            feasible = feasible && v<=1e-9;
            if mpc.mode<=2
                wS = 0.2;
                if mpc.mode==2, wS=1.2; end
                cost = cost+0.4*e2+0.4*u+wS*sw+5*v^2;
            else
                cost = cost+alphaT*e2+alphaE*u+alphaS*sw;
                if mpc.mode==3, cost=cost+5*v^2; end
            end
            prev = u;
        end
        if (mpc.mode~=4 || feasible) && cost<best
            best=cost; u_opt=seq(1);
        end
        % Lexicographic fallback: minimize predicted squared violation,
        % then aligned objective. Only used if hard problem infeasible.
        if violationCost<bestFallback || ...
                (violationCost==bestFallback && cost<bestFallbackCost)
            bestFallback=violationCost; bestFallbackCost=cost;
            fallbackAction=seq(1);
        end
    end
    fallback = isinf(best);
    if fallback, u_opt=fallbackAction; end
end

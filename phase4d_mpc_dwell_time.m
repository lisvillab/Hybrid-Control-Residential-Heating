%% EECS 563 - PHASE 4D: MINIMUM DWELL TIME
% Standalone adaptation of Phase 4C. No optimization toolbox required.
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

%% 2. Dwell-time experiments
mpc.Np = 6;
mpc.dt = p.dt_mpc;
mpc.a = exp(-mpc.dt/(p.R*p.C));
mpc.b = p.R*p.P_heater*(1-mpc.a);
steps_per_mpc = round(p.dt_mpc/p.dt);
t = 0:p.dt:((p.warmup_days+p.sim_days)*86400);
T_out = 2+8*sin(2*pi*t/86400);
sequences = make_binary_sequences(mpc.Np);
labels = strings(8,1);
mode = repelem([3;4],4);
n = repmat((1:4)',2,1);
for i=1:8
    cfg = mpc;
    cfg.mode = mode(i);
    cfg.min_dwell_steps = n(i);
    assert(n(i)<=cfg.Np);
    configs(i) = cfg;
    kind = "Soft";
    if mode(i)==4, kind="Hard"; end
    labels(i) = kind + " n=" + string(n(i));
    timer = tic;
    r = run_mpc(p,cfg,t,T_out,sequences,steps_per_mpc,ref);
    r.runtime = toc(timer);
    runs(i) = r;
    fprintf('%s | J=%.4f | calls=%d | skipped=%d | comfort=%.4f h/day\n', ...
        char(labels(i)),r.J,r.calls,r.locked,r.comfort_hours_per_day);
end
%% 3. Results and diagnostics
Results = table(labels,n,n*p.dt_mpc/60,[runs.energy_per_day]', ...
    [runs.RMSE]',[runs.switches_per_day]',[runs.comfort_hours_per_day]', ...
    [runs.J]',[runs.calls]',[runs.locked]',[runs.call_reduction]', ...
    'VariableNames',{'Controller','DwellSteps','Dwell_min','Energy_kWh_day', ...
    'RMSE_degC','Switches_day','Comfort_h_day','NormalizedJ', ...
    'MPCCalls','SkippedCalls','CallReduction_pct'});
Diagnostics = table(labels,[runs.minT]',[runs.maxT]',[runs.fallback_calls]', ...
    [runs.min_completed_dwell]',[runs.candidates]',[runs.runtime]', ...
    'VariableNames',{'Controller','MinT_degC','MaxT_degC','FallbackCalls', ...
    'MinCompletedDwell_min','CandidateEvaluations','Runtime_s'});
disp(Results); disp(Diagnostics);
% Regression against displayed Phase 4C values (rounded).
assert(abs(runs(1).J-1.1062)<0.001,'Soft n=1 differs from Phase 4C');
assert(abs(runs(5).J-1.1206)<0.001,'Hard n=1 differs from Phase 4C');
assert(runs(1).calls==1008 && runs(5).calls==1008);
%% 4. Figures
figure('Name','Phase 4D - Objective and computation');
subplot(2,1,1); bar(reshape([runs.J],4,2)); grid on;
ylabel('Normalized J'); legend('Soft','Hard'); xticklabels({'10','20','30','40'});
xlabel('Minimum dwell [min]');
subplot(2,1,2); bar(reshape([runs.calls],4,2)); grid on;
ylabel('MPC calls / 7 days'); legend('Soft','Hard'); xticklabels({'10','20','30','40'});
xlabel('Minimum dwell [min]');
figure('Name','Phase 4D - Performance');
metrics = {[runs.energy_per_day],[runs.RMSE],[runs.switches_per_day],[runs.comfort_hours_per_day]};
units = {'Energy [kWh/day]','RMSE [degC]','Switches/day','Violations [h/day]'};
for i=1:4
    subplot(2,2,i); bar(reshape(metrics{i},4,2)); grid on;
    ylabel(units{i}); xlabel('Minimum dwell [min]');
    xticklabels({'10','20','30','40'}); legend('Soft','Hard');
end
figure('Name','Phase 4D - Temperature');
for j=1:2
    subplot(2,1,j); hold on;
    for i=(j-1)*4+(1:4)
        plot(runs(i).time,runs(i).T,'DisplayName',char(labels(i)));
    end
    yline(p.T_min,'r:','HandleVisibility','off');
    yline(p.T_max,'r:','HandleVisibility','off');
    yline(p.T_ref,'k--','HandleVisibility','off');
    grid on; legend('Location','best'); xlabel('Evaluation time [days]');
    ylabel('Indoor temperature [degC]');
end
figure('Name','Phase 4D - Heater commands');
for i=1:8
    subplot(4,2,2*(n(i)-1)+1+(mode(i)==4));
    stairs(runs(i).time_u,runs(i).u); xlim([0 1]); ylim([-0.1 1.1]);
    yticks([0 1]); yticklabels({'OFF','ON'}); grid on;
    title(labels(i)); xlabel('Evaluation time [days]');
end
writetable(Results,'phase4d_results.csv');
writetable(Diagnostics,'phase4d_diagnostics.csv');
save('phase4d_results.mat','runs','configs','Results','Diagnostics','p','ref');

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
    calls = false(1,N-1);
    locked = false(1,N-1);
    candidates = zeros(1,N-1);
    for k = 1:(N-1)
        if mod(k-1,steps_per_mpc)==0
            forecast = zeros(1,mpc.Np);
            for j = 1:mpc.Np
                future_time = t(k)+(j-1)*mpc.dt;
                forecast(j) = 2+8*sin(2*pi*future_time/(24*3600));
            end
            n = mpc.min_dwell_steps;
            if elapsed_steps < n
                new_state = heater_state;
                locked(k) = true;
            else
                keep_mode = sequences(:,1) == heater_state;
                same_block = all(sequences(:,1:n) == sequences(:,1),2);
                valid = sequences(keep_mode | same_block,:);
                calls(k) = true;
                candidates(k) = size(valid,1);
                [new_state, fallback(k)] = solve_aligned(T(k),heater_state, ...
                    forecast,valid,p,mpc,ref);
            end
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
    r.calls = sum(calls(first_eval:end));
    r.locked = sum(locked(first_eval:end));
    r.candidates = sum(candidates(first_eval:end));
    r.call_reduction = 100*r.locked/(r.calls+r.locked);
    assert(r.calls+r.locked == p.sim_days*86400/p.dt_mpc);
    transitions = find(diff(u)~=0)+1;
    durations = diff(transitions)*p.dt/60;
    r.min_completed_dwell = NaN;
    if ~isempty(durations)
        r.min_completed_dwell = min(durations);
        assert(all(durations >= mpc.min_dwell_steps*p.dt_mpc/60), ...
            'Executed dwell-time violation');
    end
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

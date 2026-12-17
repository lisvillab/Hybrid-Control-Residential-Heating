%% EECS 563 - PHASE 4E: HORIZON SENSITIVITY
% Standalone adaptation of Phase 4D. No optimization toolbox required.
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

%% 2. Horizon and dwell-time experiments
horizons = [6 8 10 12];
steps_per_mpc = round(p.dt_mpc/p.dt);
t = 0:p.dt:((p.warmup_days+p.sim_days)*86400);
T_out = 2+8*sin(2*pi*t/86400);
idx = 0;
for H = horizons
    sequences = make_binary_sequences(H);
    for mode = [3 4]
        for n = 1:4
            idx = idx+1;
            cfg.Np = H;
            cfg.dt = p.dt_mpc;
            cfg.a = exp(-cfg.dt/(p.R*p.C));
            cfg.b = p.R*p.P_heater*(1-cfg.a);
            cfg.mode = mode;
            cfg.min_dwell_steps = n;
            configs(idx) = cfg;
            kind = "Soft";
            if mode==4, kind="Hard"; end
            labels(idx,1) = kind;
            horizon(idx,1) = H;
            dwell(idx,1) = n;
            timer = tic;
            r = run_mpc(p,cfg,t,T_out,sequences,steps_per_mpc,ref);
            r.runtime = toc(timer);
            runs(idx) = r;
            fprintf('%s H=%d n=%d | J=%.4f | calls=%d | comfort=%.4f h/day | fallback=%d\n', ...
                char(kind),H,n,r.J,r.calls,r.comfort_hours_per_day,r.fallback_calls);
        end
    end
end
%% 3. Results
Results = table(labels,horizon,horizon*p.dt_mpc/60,dwell,dwell*p.dt_mpc/60, ...
    [runs.energy_per_day]',[runs.RMSE]',[runs.switches_per_day]', ...
    [runs.comfort_hours_per_day]',[runs.J]',[runs.calls]',[runs.locked]', ...
    [runs.call_reduction]',[runs.candidates]',[runs.candidates]'.*horizon, ...
    [runs.fallback_calls]',[runs.minT]',[runs.maxT]', ...
    [runs.min_completed_dwell]',[runs.runtime]', ...
    'VariableNames',{'Controller','Np','Horizon_min','DwellSteps','Dwell_min', ...
    'Energy_kWh_day','RMSE_degC','Switches_day','Comfort_h_day','NormalizedJ', ...
    'MPCCalls','SkippedCalls','CallReduction_pct','CandidateEvaluations', ...
    'PredictionStageEvaluations','FallbackCalls','MinT_degC','MaxT_degC', ...
    'MinCompletedDwell_min','Runtime_s'});
disp(Results);
% Regression against Phase 4D for H=6, all dwell settings.
assert(all(abs([runs(1:4).J]-1.1062)<0.001));
assert(all(abs([runs(5:8).J]-1.1206)<0.001));
assert(isequal([runs(1:8).calls],[1008 878 748 617 1008 855 701 547]));
% Compare only observed comfort-compliant, fallback-free configurations.
ok = Results.Comfort_h_day==0 & Results.FallbackCalls==0;
if any(ok)
    eligible = Results(ok,:);
    ranked = sortrows(eligible,{'NormalizedJ','PredictionStageEvaluations'});
    disp('Lowest J among comfort-compliant, fallback-free configurations:');
    disp(ranked(1,:));
else
    warning('No configuration met both screening criteria.');
end
writetable(Results,'phase4e_results.csv');
save('phase4e_results.mat','runs','configs','Results','p','ref');
%% 4. Figures
metrics = {'NormalizedJ','MPCCalls','CandidateEvaluations','PredictionStageEvaluations', ...
    'Energy_kWh_day','RMSE_degC','Switches_day','Comfort_h_day','FallbackCalls','Runtime_s'};
for m = 1:numel(metrics)
    figure('Name',['Phase 4E - ' metrics{m}]);
    for j = 1:2
        subplot(1,2,j); hold on;
        kind = "Soft"; if j==2, kind="Hard"; end
        for n = 1:4
            sel = Results.Controller==kind & Results.DwellSteps==n;
            plot(Results.Np(sel),Results.(metrics{m})(sel),'-o', ...
                'DisplayName',sprintf('n=%d (%d min)',n,10*n));
        end
        grid on; xlabel('Prediction horizon [steps]'); ylabel(metrics{m},'Interpreter','none');
        title(kind); xticks(horizons); legend('Location','best');
    end
end
figure('Name','Phase 4E - Cost versus computational effort');
for j=1:2
    subplot(1,2,j); hold on;
    kind="Soft"; if j==2, kind="Hard"; end
    for n=1:4
        sel=Results.Controller==kind & Results.DwellSteps==n;
        scatter(Results.PredictionStageEvaluations(sel),Results.NormalizedJ(sel),40,'filled', ...
            'DisplayName',sprintf('n=%d',n));
    end
    set(gca,'XScale','log'); grid on; title(kind);
    xlabel('Prediction stage evaluations'); ylabel('Normalized J'); legend('Location','best');
end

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
    % Vectorized across candidates; same stage cost and tie ordering as 4D.
    alphaT = ref.wT/ref.MSE;
    alphaE = ref.wE*(p.P_electric/1000)*24/ref.E;
    alphaS = ref.wS*(86400/mpc.dt)/ref.S;
    M = size(sequences,1);
    T = repmat(T0,M,1); prev = repmat(u_previous,M,1);
    cost = zeros(M,1); violationCost = zeros(M,1);
    feasible = true(M,1);
    for j=1:mpc.Np
        u = sequences(:,j);
        T = mpc.a*T+(1-mpc.a)*forecast(j)+mpc.b*u;
        e2 = (T-p.T_ref).^2;
        sw = abs(u-prev);
        v = max(max(p.T_min-T,T-p.T_max),0);
        violationCost = violationCost+v.^2;
        feasible = feasible & (v<=1e-9);
        cost = cost+alphaT*e2+alphaE*u+alphaS*sw;
        if mpc.mode==3, cost=cost+5*v.^2; end
        prev = u;
    end
    % Hard formulation: screen predicted endpoint comfort constraints.
    masked = cost;
    if mpc.mode==4, masked(~feasible)=inf; end
    [best,idx] = min(masked);
    fallback = isinf(best);
    if fallback
        eligible = find(violationCost==min(violationCost));
        [~,local] = min(cost(eligible));
        idx = eligible(local);
    end
    u_opt = sequences(idx,1);
end

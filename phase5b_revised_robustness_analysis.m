%% EECS 563 - PHASE 5B: ROBUSTNESS AND MULTI-SCENARIO EVALUATION
% Standalone MATLAB script; no toolboxes required.
% Uses Phase 4E aligned objective and conditional dwell-time optimization.
% Hysteresis controllers are reconstructed from previously reported thresholds.
% For exact replication of Phase 3B, replace the hysteresis logic with its
% original implementation if it differs from the simple logic below.
clear; clc; close all;

%% 1. Common plant, evaluation and scoring
p.R = 0.01;                  % degC/W
p.C = 1e7;                   % J/degC
p.P_heater = 4000;           % thermal W
p.P_electric = 4000;         % electrical W
p.dt = 60;                   % plant integration: 1 minute
p.dt_mpc = 600;              % MPC updates: 10 minutes
p.T_ref = 21;
p.T_min = 20;
p.T_max = 22;
p.warmup_days = 1;
p.sim_days = 7;
p.T_initial = 21;

ref.E = 47.5143; ref.MSE = 0.3380; ref.S = 7.3571;
ref.wE = 0.4; ref.wT = 0.4; ref.wS = 0.2;

% Original Phase 3B lookup table
lookup.outdoor = [-10 0 5 10];
lookup.low = [20.4 20.3 20.3 20.4];
lookup.high = [21.6 21.6 21.7 21.6];

% Revised Phase 4E configurations (selected for this comparison).
mpcSoft.Np=10; mpcSoft.min_dwell_steps=4;
mpcSoft.dt=p.dt_mpc; mpcSoft.mode=3;
mpcSoft.a=exp(-mpcSoft.dt/(p.R*p.C));
mpcSoft.b=p.R*p.P_heater*(1-mpcSoft.a);
mpcHard=mpcSoft; mpcHard.mode=4;
assert(mpcSoft.Np>mpcSoft.min_dwell_steps);

%% 2. Scenarios: weather, forecast bias, thermal-model mismatch, initial T
% Forecast bias applies to MPC ONLY; outdoor temperature used by the plant
% is always the actual scenario weather.
scenarios = struct( ...
    'name', {'Daily cycle','Cold snap','Rapid weather change', ...
             'Forecast +3C bias','Forecast -3C bias', ...
             'Poor insulation','Higher thermal mass','Cold initial room'}, ...
    'weather', {'daily','cold','rapid','daily','daily','daily','daily','daily'}, ...
    'forecast_bias', {0,0,0,3,-3,0,0,0}, ...
    'R_factor', {1,1,1,1,1,0.75,1,1}, ...
    'C_factor', {1,1,1,1,1,1,1.4,1}, ...
    'T_initial', {21,21,21,21,21,21,21,18});

names = {'Conventional','Optimal Fixed','Adaptive', ...
         'Soft Hybrid MPC','Hard Hybrid MPC'};
nSc = numel(scenarios); nCtrl = numel(names);
N = round((p.warmup_days+p.sim_days)*86400/p.dt);
t = (0:N)*p.dt;
steps_per_mpc = round(p.dt_mpc/p.dt);
assert(steps_per_mpc*p.dt==p.dt_mpc,'Invalid time-step ratio.');
seqSoft = binary_sequences(mpcSoft.Np);
seqHard = binary_sequences(mpcHard.Np);

nRows = nSc*nCtrl;
Scenario = strings(nRows,1); Controller = strings(nRows,1);
Energy_kWh_day = zeros(nRows,1); RMSE_degC = zeros(nRows,1);
MSE_degC2 = zeros(nRows,1); Switches_day = zeros(nRows,1);
Comfort_h_day = zeros(nRows,1); NormalizedJ = zeros(nRows,1);
MAE_degC = zeros(nRows,1); Duty_pct = zeros(nRows,1);
MinIndoor_degC = zeros(nRows,1); MaxIndoor_degC = zeros(nRows,1);
Runtime_s = zeros(nRows,1);
MPCCalls=nan(nRows,1); SkippedCalls=MPCCalls; CandidateEvaluations=MPCCalls;
FallbackCalls=MPCCalls; DwellViolations=MPCCalls; CallReduction_pct=MPCCalls;
Recovery_min=MPCCalls; InitialComfort_h=zeros(nRows,1);
FullRunFallbackCalls=MPCCalls;

% Keep traces for one nominal and one difficult scenario
traces = cell(nSc,nCtrl);
fprintf('=============================================\n');
fprintf('PHASE 5B - ROBUSTNESS AND MULTI-SCENARIO TESTS\n');
fprintf('=============================================\n');
fprintf('%d scenarios x %d controllers = %d simulations\n', ...
    nSc,nCtrl,nRows);
fprintf('%d evaluation days + %d warm-up day\n\n', ...
    p.sim_days,p.warmup_days);

%% 3. Run all controllers on the same actual weather for each scenario
for s = 1:nSc
    sc = scenarios(s);
    ps = p;
    ps.R = p.R*sc.R_factor;
    ps.C = p.C*sc.C_factor;
    ps.T_initial = sc.T_initial;
    actualWeather = weather_profile(t,sc.weather);
    fprintf('Scenario %d/%d: %s\n',s,nSc,sc.name);
    for c = 1:nCtrl
        startTime = tic;
        switch c
            case 1
                r = run_hysteresis(ps,t,actualWeather,ref, ...
                    'fixed',20,22,lookup);
            case 2
                r = run_hysteresis(ps,t,actualWeather,ref, ...
                    'fixed',20.4,21.6,lookup);
            case 3
                r = run_hysteresis(ps,t,actualWeather,ref, ...
                    'adaptive',NaN,NaN,lookup);
            case 4
                r = run_mpc_scenario(ps,p,mpcSoft,t, ...
                    actualWeather,sc,seqSoft,steps_per_mpc,ref);
            case 5
                r = run_mpc_scenario(ps,p,mpcHard,t, ...
                    actualWeather,sc,seqHard,steps_per_mpc,ref);
        end
        row = (s-1)*nCtrl+c;
        Scenario(row) = string(sc.name);
        Controller(row) = string(names{c});
        Energy_kWh_day(row) = r.energy_per_day;
        RMSE_degC(row) = r.RMSE;
        MSE_degC2(row) = r.MSE;
        MAE_degC(row) = r.MAE;
        Switches_day(row) = r.switches_per_day;
        Comfort_h_day(row) = r.comfort_hours_per_day;
        Duty_pct(row) = r.duty_pct;
        MinIndoor_degC(row) = r.min_T;
        MaxIndoor_degC(row) = r.max_T;
        NormalizedJ(row) = r.J;
        Runtime_s(row) = toc(startTime);
        traces{s,c} = r;
        Recovery_min(row)=r.recovery_min;
        InitialComfort_h(row)=r.initial_comfort_h;
        if c>=4
            MPCCalls(row)=r.calls; SkippedCalls(row)=r.locked;
            CandidateEvaluations(row)=r.candidates;
            FallbackCalls(row)=r.fallback_calls;
            FullRunFallbackCalls(row)=r.full_fallback_calls;
            DwellViolations(row)=r.dwell_violations;
            CallReduction_pct(row)=100*r.locked/(r.calls+r.locked);
        end
        fprintf('  %-14s E=%7.3f RMSE=%6.3f Sw=%6.2f ', ...
            names{c},r.energy_per_day,r.RMSE,r.switches_per_day);
        fprintf('Comfort=%6.3f J=%7.4f\n',r.comfort_hours_per_day,r.J);
    end
    fprintf('\n');
end

%% 4. Full results and per-controller robustness summary
Results = table(Scenario,Controller,Energy_kWh_day,RMSE_degC, ...
    MAE_degC,MSE_degC2,Switches_day,Comfort_h_day,Duty_pct, ...
    MinIndoor_degC,MaxIndoor_degC,NormalizedJ,Runtime_s, ...
    MPCCalls,SkippedCalls,CandidateEvaluations,FallbackCalls, ...
    FullRunFallbackCalls,DwellViolations,CallReduction_pct,Recovery_min,InitialComfort_h);

MeanEnergy = zeros(nCtrl,1); MeanRMSE = zeros(nCtrl,1);
MeanSwitches = zeros(nCtrl,1); MeanComfort = zeros(nCtrl,1);
MeanJ = zeros(nCtrl,1); WorstJ = zeros(nCtrl,1);
WorstComfort = zeros(nCtrl,1); WorstRMSE = zeros(nCtrl,1);
for c = 1:nCtrl
    idx = c:nCtrl:nRows;
    MeanEnergy(c) = mean(Energy_kWh_day(idx));
    MeanRMSE(c) = mean(RMSE_degC(idx));
    MeanSwitches(c) = mean(Switches_day(idx));
    MeanComfort(c) = mean(Comfort_h_day(idx));
    MeanJ(c) = mean(NormalizedJ(idx));
    WorstJ(c) = max(NormalizedJ(idx));
    WorstComfort(c) = max(Comfort_h_day(idx));
    WorstRMSE(c) = max(RMSE_degC(idx));
end
Summary = table(string(names(:)),MeanEnergy,MeanRMSE,MeanSwitches, ...
    MeanComfort,MeanJ,WorstJ,WorstComfort,WorstRMSE, ...
    'VariableNames',{'Controller','MeanEnergy_kWh_day', ...
    'MeanRMSE_degC','MeanSwitches_day','MeanComfort_h_day', ...
    'MeanJ','WorstJ','WorstComfort_h_day','WorstRMSE_degC'});

fprintf('=== ROBUSTNESS SUMMARY (ALL SCENARIOS) ===\n');
disp(Summary);
[~,bestMean] = min(MeanJ);
[~,bestWorst] = min(WorstJ);
fprintf('Lowest mean J: %s (%.4f)\n',names{bestMean},MeanJ(bestMean));
fprintf('Lowest worst-case J: %s (%.4f)\n',names{bestWorst},WorstJ(bestWorst));
fprintf(['NOTE: Equal scenario weighting is used. Forecast-bias scenarios ', ...
    'are not independent weather conditions.\n']);
fprintf(['NOTE: No guarantee of comfort under all scenarios. ', ...
    'Check Comfort_h_day and minimum indoor T.\n\n']);

%% 5. Figures
figure('Name','Phase 5B - Normalized Cost by Scenario');
Jmat = reshape(NormalizedJ,nCtrl,nSc)';
bar(Jmat,'grouped'); grid on;
set(gca,'XTick',1:nSc,'XTickLabel',{scenarios.name});
xtickangle(25); ylabel('Normalized J');
title('Normalized Objective Across Scenarios');
legend(names,'Location','bestoutside');

figure('Name','Phase 5B - Comfort Violations by Scenario');
Cmat = reshape(Comfort_h_day,nCtrl,nSc)';
bar(Cmat,'grouped'); grid on;
set(gca,'XTick',1:nSc,'XTickLabel',{scenarios.name});
xtickangle(25); ylabel('Hours outside comfort per day');
title('Thermal Comfort Violations');
legend(names,'Location','bestoutside');

figure('Name','Phase 5B - Mean Performance');
subplot(3,1,1); bar(MeanEnergy); ylabel('kWh/day'); grid on;
title('Mean Daily Energy Across Scenarios');
set(gca,'XTick',1:nCtrl,'XTickLabel',names);
subplot(3,1,2); bar(MeanRMSE); ylabel('degC'); grid on;
title('Mean Temperature RMSE');
set(gca,'XTick',1:nCtrl,'XTickLabel',names);
subplot(3,1,3); bar(MeanSwitches); ylabel('Events/day'); grid on;
title('Mean Switching Frequency');
set(gca,'XTick',1:nCtrl,'XTickLabel',names);

figure('Name','Phase 5B - Nominal Temperature Traces'); hold on;
for c = 1:nCtrl
    plot(traces{1,c}.time,traces{1,c}.T,'LineWidth',0.8);
end
yline(p.T_min,'k:','Minimum comfort');
yline(p.T_max,'k:','Maximum comfort');
xlabel('Evaluation time [days]'); ylabel('Indoor temperature [degC]');
title('Nominal Weather: All Controllers'); grid on;
legend([names,{'Minimum comfort','Maximum comfort'}], ...
    'Location','bestoutside');

figure('Name','Phase 5B - Cold Snap Temperature Traces'); hold on;
for c = 1:nCtrl
    plot(traces{2,c}.time,traces{2,c}.T,'LineWidth',0.8);
end
yline(p.T_min,'k:','Minimum comfort');
yline(p.T_max,'k:','Maximum comfort');
xlabel('Evaluation time [days]'); ylabel('Indoor temperature [degC]');
title('Cold Snap: All Controllers'); grid on;
legend([names,{'Minimum comfort','Maximum comfort'}], ...
    'Location','bestoutside');

figure('Name','Phase 5B - Mean and worst cost');
bar([MeanJ WorstJ]); grid on; ylabel('Normalized J');
set(gca,'XTick',1:nCtrl,'XTickLabel',names); legend('Mean','Worst');
figure('Name','Phase 5B - MPC computational effort');
for j=1:3
    subplot(3,1,j);
    fields={'MPCCalls','CandidateEvaluations','CallReduction_pct'};
    values=reshape(Results.(fields{j}),nCtrl,nSc)';
    bar(values(:,4:5)); grid on; ylabel(fields{j},'Interpreter','none');
    set(gca,'XTick',1:nSc,'XTickLabel',{scenarios.name}); xtickangle(25);
    legend(names(4:5),'Location','best');
end
figure('Name','Phase 5B - Nominal heater commands');
for c=1:nCtrl
    subplot(nCtrl,1,c); r=traces{1,c};
    stairs(r.time(1:end-1),r.u); ylim([-0.1 1.1]); grid on;
    ylabel(names{c}); xlim([0 1]);
end
xlabel('Evaluation time [days]');
disp(Results);
disp(Results(Scenario=="Cold initial room",{'Controller','Recovery_min','InitialComfort_h','FullRunFallbackCalls'}));

%% 6. Save
writetable(Results,'phase5b_scenario_results.csv');
writetable(Summary,'phase5b_robustness_summary.csv');
save('phase5b_robustness_results.mat','Results','Summary', ...
    'scenarios','names','traces','p','ref','lookup', ...
    'mpcSoft','mpcHard');
fprintf('Saved phase5b_scenario_results.csv\n');
fprintf('Saved phase5b_robustness_summary.csv\n');
fprintf('Saved phase5b_robustness_results.mat\n');

%% =============================================================
% LOCAL FUNCTIONS
%% =============================================================
function out = weather_profile(t,kind)
    hours = t/3600;
    base = 2+8*sin(2*pi*hours/24);
    switch kind
        case 'daily'
            out = base;
        case 'cold'
            % Cold snap from simulation day 3 through day 5
            out = base-12*(hours>=72 & hours<120);
        case 'rapid'
            % Abrupt, alternating weather fronts every 12 hours
            out = base+5*sign(sin(2*pi*hours/24+pi/4));
        otherwise
            error('Unknown weather scenario: %s',kind);
    end
end

function r = run_hysteresis(p,t,out,ref,mode,low,high,lookup)
    N = numel(t);
    T = zeros(1,N); T(1) = p.T_initial;
    u = zeros(1,N-1); state = 0;
    for k = 1:N-1
        if strcmp(mode,'adaptive')
            % Saturate outside the trained weather range
            loOut = min(max(out(k),lookup.outdoor(1)),lookup.outdoor(end));
            low = interp1(lookup.outdoor,lookup.low,loOut,'linear');
            high = interp1(lookup.outdoor,lookup.high,loOut,'linear');
        end
        if T(k)<=low, state=1;
        elseif T(k)>=high, state=0;
        end
        u(k)=state;
        T(k+1)=T(k)+p.dt*((out(k)-T(k))/(p.R*p.C) ...
            +p.P_heater*state/p.C);
    end
    r = metrics(p,t,T,u,ref);
end

function r = run_mpc_scenario(pActual,pModel,mpc,t,out,sc,seq,block,ref)
    N=numel(t); T=zeros(1,N); T(1)=pActual.T_initial;
    u=zeros(1,N-1); state=0; n=mpc.min_dwell_steps; age=n;
    calls=false(1,N-1); locked=calls; fallback=calls;
    candidates=zeros(1,N-1);
    same_block=all(seq(:,1:n)==seq(:,1),2);
    for k=1:N-1
        if mod(k-1,block)==0
            if age<n
                locked(k)=true; newState=state;
            else
                forecast=weather_profile(t(k)+(0:mpc.Np-1)*mpc.dt,sc.weather)+sc.forecast_bias;
                valid=seq((seq(:,1)==state)|same_block,:);
                calls(k)=true; candidates(k)=size(valid,1);
                [newState,fallback(k)]=solve_aligned(T(k),state,forecast,valid,pModel,mpc,ref);
            end
            if newState~=state, state=newState; age=0; end
        end
        u(k)=state;
        T(k+1)=T(k)+pActual.dt*((out(k)-T(k))/(pActual.R*pActual.C)+pActual.P_heater*state/pActual.C);
        if mod(k,block)==0, age=age+1; end
    end
    r=metrics(pActual,t,T,u,ref);
    first=round(pActual.warmup_days*86400/pActual.dt)+1;
    r.calls=sum(calls(first:end)); r.locked=sum(locked(first:end));
    r.candidates=sum(candidates(first:end));
    r.fallback_calls=sum(fallback(first:end)); r.full_fallback_calls=sum(fallback);
    r.dwell_violations=sum(diff(find(diff(u)~=0)) * pActual.dt < n*mpc.dt);
    assert(r.calls+r.locked==pActual.sim_days*86400/mpc.dt);
    assert(r.dwell_violations==0,'Executed dwell violation');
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


function seq = binary_sequences(Np)
    assert(Np>=1 && Np<=16 && Np==floor(Np));
    seq=zeros(2^Np,Np);
    for i=0:(2^Np-1)
        seq(i+1,:)=bitget(uint32(i),Np:-1:1);
    end
end

function r = metrics(p,t,T,u,ref)
    first=round(p.warmup_days*86400/p.dt)+1;
    x=T(first:end-1); ue=u(first:end);
    if first>1, previous=u(first-1); else, previous=0; end
    r.time=(t(first:end)-t(first))/86400;
    r.T=T(first:end); r.u=ue;
    r.energy_per_day=sum(ue)*p.P_electric*p.dt/ ...
        (3.6e6*p.sim_days);
    error=x-p.T_ref;
    r.MSE=mean(error.^2); r.RMSE=sqrt(r.MSE);
    r.MAE=mean(abs(error));
    r.switches_per_day=sum(abs(diff([previous ue])))/p.sim_days;
    r.comfort_hours_per_day=sum(x<p.T_min | x>p.T_max)* ...
        p.dt/(3600*p.sim_days);
    r.duty_pct=100*mean(ue);
    r.min_T=min(x); r.max_T=max(x);
    hit=find(T>=p.T_min & T<=p.T_max,1);
    r.recovery_min=NaN;
    if ~isempty(hit), r.recovery_min=t(hit)/60; end
    initial=T(1:first-1);
    r.initial_comfort_h=sum(initial<p.T_min | initial>p.T_max)*p.dt/3600;
    r.J=ref.wE*(r.energy_per_day/ref.E) ...
        +ref.wT*(r.MSE/ref.MSE) ...
        +ref.wS*(r.switches_per_day/ref.S);
end

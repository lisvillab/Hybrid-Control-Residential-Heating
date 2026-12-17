%% EECS 563 - PHASE 5: ROBUSTNESS AND MULTI-SCENARIO EVALUATION
% Standalone MATLAB script; no toolboxes required.
% Based on the Phase 4B thermal model, cost normalization and MPC settings.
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

% Original Phase 4 MPC and selected Phase 4B MPC
mpcOriginal.Np = 6; mpcOriginal.wS = 0.2;
mpcTuned.Np = 6; mpcTuned.wS = 1.2;
mpcOriginal.min_dwell_steps = 0;
mpcTuned.min_dwell_steps = 0;
for z = 1:2
    if z==1, m = mpcOriginal; else, m = mpcTuned; end
    m.dt = p.dt_mpc;
    m.wT = 0.4; m.wE = 0.4; m.wV = 5.0; m.error_scale = 1;
    m.a = exp(-m.dt/(p.R*p.C));
    m.b = p.R*p.P_heater*(1-m.a);
    if z==1, mpcOriginal=m; else, mpcTuned=m; end
end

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
         'Original MPC','Tuned MPC'};
nSc = numel(scenarios); nCtrl = numel(names);
N = round((p.warmup_days+p.sim_days)*86400/p.dt);
t = (0:N)*p.dt;
steps_per_mpc = round(p.dt_mpc/p.dt);
assert(steps_per_mpc*p.dt==p.dt_mpc,'Invalid time-step ratio.');
seqOriginal = binary_sequences(mpcOriginal.Np);
seqTuned = binary_sequences(mpcTuned.Np);

nRows = nSc*nCtrl;
Scenario = strings(nRows,1); Controller = strings(nRows,1);
Energy_kWh_day = zeros(nRows,1); RMSE_degC = zeros(nRows,1);
MSE_degC2 = zeros(nRows,1); Switches_day = zeros(nRows,1);
Comfort_h_day = zeros(nRows,1); NormalizedJ = zeros(nRows,1);
MAE_degC = zeros(nRows,1); Duty_pct = zeros(nRows,1);
MinIndoor_degC = zeros(nRows,1); MaxIndoor_degC = zeros(nRows,1);
Runtime_s = zeros(nRows,1);

% Keep traces for one nominal and one difficult scenario
traces = cell(nSc,nCtrl);
fprintf('=============================================\n');
fprintf('PHASE 5 - ROBUSTNESS AND MULTI-SCENARIO TESTS\n');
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
                r = run_mpc_scenario(ps,p,mpcOriginal,t, ...
                    actualWeather,sc,seqOriginal,steps_per_mpc,ref);
            case 5
                r = run_mpc_scenario(ps,p,mpcTuned,t, ...
                    actualWeather,sc,seqTuned,steps_per_mpc,ref);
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
        fprintf('  %-14s E=%7.3f RMSE=%6.3f Sw=%6.2f ', ...
            names{c},r.energy_per_day,r.RMSE,r.switches_per_day);
        fprintf('Comfort=%6.3f J=%7.4f\n',r.comfort_hours_per_day,r.J);
    end
    fprintf('\n');
end

%% 4. Full results and per-controller robustness summary
Results = table(Scenario,Controller,Energy_kWh_day,RMSE_degC, ...
    MAE_degC,MSE_degC2,Switches_day,Comfort_h_day,Duty_pct, ...
    MinIndoor_degC,MaxIndoor_degC,NormalizedJ,Runtime_s);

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
figure('Name','Phase 5 - Normalized Cost by Scenario');
Jmat = reshape(NormalizedJ,nCtrl,nSc)';
bar(Jmat,'grouped'); grid on;
set(gca,'XTick',1:nSc,'XTickLabel',{scenarios.name});
xtickangle(25); ylabel('Normalized J');
title('Normalized Objective Across Scenarios');
legend(names,'Location','bestoutside');

figure('Name','Phase 5 - Comfort Violations by Scenario');
Cmat = reshape(Comfort_h_day,nCtrl,nSc)';
bar(Cmat,'grouped'); grid on;
set(gca,'XTick',1:nSc,'XTickLabel',{scenarios.name});
xtickangle(25); ylabel('Hours outside comfort per day');
title('Thermal Comfort Violations');
legend(names,'Location','bestoutside');

figure('Name','Phase 5 - Mean Performance');
subplot(3,1,1); bar(MeanEnergy); ylabel('kWh/day'); grid on;
title('Mean Daily Energy Across Scenarios');
set(gca,'XTick',1:nCtrl,'XTickLabel',names);
subplot(3,1,2); bar(MeanRMSE); ylabel('degC'); grid on;
title('Mean Temperature RMSE');
set(gca,'XTick',1:nCtrl,'XTickLabel',names);
subplot(3,1,3); bar(MeanSwitches); ylabel('Events/day'); grid on;
title('Mean Switching Frequency');
set(gca,'XTick',1:nCtrl,'XTickLabel',names);

figure('Name','Phase 5 - Nominal Temperature Traces'); hold on;
for c = 1:nCtrl
    plot(traces{1,c}.time,traces{1,c}.T,'LineWidth',0.8);
end
yline(p.T_min,'k:','Minimum comfort');
yline(p.T_max,'k:','Maximum comfort');
xlabel('Evaluation time [days]'); ylabel('Indoor temperature [degC]');
title('Nominal Weather: All Controllers'); grid on;
legend([names,{'Minimum comfort','Maximum comfort'}], ...
    'Location','bestoutside');

figure('Name','Phase 5 - Cold Snap Temperature Traces'); hold on;
for c = 1:nCtrl
    plot(traces{2,c}.time,traces{2,c}.T,'LineWidth',0.8);
end
yline(p.T_min,'k:','Minimum comfort');
yline(p.T_max,'k:','Maximum comfort');
xlabel('Evaluation time [days]'); ylabel('Indoor temperature [degC]');
title('Cold Snap: All Controllers'); grid on;
legend([names,{'Minimum comfort','Maximum comfort'}], ...
    'Location','bestoutside');

%% 6. Save
writetable(Results,'phase5_scenario_results.csv');
writetable(Summary,'phase5_robustness_summary.csv');
save('phase5_robustness_results.mat','Results','Summary', ...
    'scenarios','names','traces','p','ref','lookup', ...
    'mpcOriginal','mpcTuned');
fprintf('Saved phase5_scenario_results.csv\n');
fprintf('Saved phase5_robustness_summary.csv\n');
fprintf('Saved phase5_robustness_results.mat\n');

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
    N = numel(t);
    T = zeros(1,N); T(1)=pActual.T_initial;
    u = zeros(1,N-1); state=0;
    age = max(1,mpc.min_dwell_steps);
    for k = 1:N-1
        if mod(k-1,block)==0
            forecast = zeros(1,mpc.Np);
            for j=1:mpc.Np
                future_t = t(k)+(j-1)*mpc.dt;
                forecast(j) = weather_profile(future_t,sc.weather) ...
                    +sc.forecast_bias;
            end
            newState = choose_mpc(T(k),state,age,forecast,seq, ...
                pModel,mpc);
            if newState~=state, state=newState; age=0; end
        end
        u(k)=state;
        T(k+1)=T(k)+pActual.dt*((out(k)-T(k))/ ...
            (pActual.R*pActual.C)+pActual.P_heater*state/pActual.C);
        if mod(k,block)==0, age=age+1; end
    end
    r=metrics(pActual,t,T,u,ref);
end

function selected = choose_mpc(T0,previous,age,forecast,seq,p,mpc)
    best=inf; selected=previous;
    for i=1:size(seq,1)
        x=T0; prev=previous; dwell=age; score=0; feasible=true;
        for j=1:mpc.Np
            next=seq(i,j);
            if next~=prev
                if dwell<mpc.min_dwell_steps
                    feasible=false; break;
                end
                dwell=0;
            end
            x=mpc.a*x+(1-mpc.a)*forecast(j)+mpc.b*next;
            violation=max([p.T_min-x,x-p.T_max,0]);
            score=score+mpc.wT*((x-p.T_ref)/mpc.error_scale)^2 ...
                +mpc.wE*next+mpc.wS*abs(next-prev) ...
                +mpc.wV*(violation/mpc.error_scale)^2;
            prev=next; dwell=dwell+1;
        end
        if feasible && score<best
            best=score; selected=seq(i,1);
        end
    end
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
    r.min_T=min(r.T); r.max_T=max(r.T);
    r.J=ref.wE*(r.energy_per_day/ref.E) ...
        +ref.wT*(r.MSE/ref.MSE) ...
        +ref.wS*(r.switches_per_day/ref.S);
end

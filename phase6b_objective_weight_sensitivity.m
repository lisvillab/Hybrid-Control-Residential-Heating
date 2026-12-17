%% EECS 563 - PHASE 6B: OBJECTIVE WEIGHT SENSITIVITY
% Standalone MATLAB script (R2019b or newer); no optimization toolbox.
% A: re-score all frozen Phase 6A policies under four weight vectors.
% B: redesign optimized hysteresis on separate constant-weather training
%    profiles, and re-optimize MPC online for each weight vector.
% Conventional hysteresis is never retuned. All evaluation scenarios and
% normalization scales remain the same. Baseline B hysteresis may differ
% from Phase 6A due to the explicitly declared new training protocol.
% No prior outputs are overwritten.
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
mpcSoftBase=mpcSoft; mpcSoftBase.min_dwell_steps=1;
mpcHardBase=mpcHard; mpcHardBase.min_dwell_steps=1;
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
         'Soft MPC n=1','Soft MPC n=4','Hard MPC n=1','Hard MPC n=4'};
nSc = numel(scenarios); nCtrl = numel(names);
N = round((p.warmup_days+p.sim_days)*86400/p.dt);
t = (0:N)*p.dt;
steps_per_mpc = round(p.dt_mpc/p.dt);
assert(steps_per_mpc*p.dt==p.dt_mpc,'Invalid time-step ratio.');
seqSoft = binary_sequences(mpcSoft.Np);

%% 3. Weight vectors and a separate offline training set
weightNames = ["Baseline";"Energy priority";"Temperature priority";"Switching priority"];
W = [0.40 0.40 0.20; 0.60 0.20 0.20; 0.20 0.60 0.20; 0.25 0.25 0.50];
assert(all(abs(sum(W,2)-1)<1e-12) && all(W(:)>=0));
nW = size(W,1);
baseRef = ref;
outDir = 'phase6b_outputs';
if ~exist(outDir,'dir'), mkdir(outDir); end
Weights = table(weightNames,W(:,1),W(:,2),W(:,3), ...
    'VariableNames',{'WeightCase','wE','wT','wS'});
disp(Weights);

% Search independent lower/upper thresholds (100 combinations).
% All candidates bracket the 21 C reference and lie in the comfort band.
[loGrid,hiGrid] = ndgrid((200:209)/10,(211:220)/10);
lowGrid = loGrid(:); highGrid = hiGrid(:);
trainTemps = lookup.outdoor;
% Precompute E/MSE/S for all candidates once using nominal plant and 1+7 days.
% Each constant-weather training condition receives equal weight for fixed
% hysteresis. Adaptive thresholds are tuned separately at each temperature.
% The eight evaluation scenarios are NOT used to select the thresholds.
train = zeros(numel(lowGrid),3,numel(trainTemps));
fprintf('Precomputing offline hysteresis training metrics...');
for q=1:numel(trainTemps)
    train(:,:,q)=train_grid(p,trainTemps(q),lowGrid,highGrid,baseRef);
end
tunedFixed = zeros(nW,2); tunedLookup = cell(nW,1);
for w=1:nW
    cost = zeros(numel(lowGrid),numel(trainTemps));
    for q=1:numel(trainTemps), cost(:,q)=train(:,:,q)*W(w,:)'; end
    [~,i]=min(mean(cost,2));
    tunedFixed(w,:)=[lowGrid(i),highGrid(i)];
    L=lookup;
    for q=1:numel(trainTemps)
        [~,i]=min(cost(:,q));
        L.low(q)=lowGrid(i); L.high(q)=highGrid(i);
    end
    tunedLookup{w}=L;
end
FixedThresholds = table(weightNames,tunedFixed(:,1),tunedFixed(:,2), ...
    'VariableNames',{'WeightCase','Tlow_degC','Thigh_degC'});
AdaptiveThresholds = table();
for w=1:nW
    L=tunedLookup{w};
    A=table(repmat(weightNames(w),numel(trainTemps),1),trainTemps(:),L.low(:),L.high(:), ...
        'VariableNames',{'WeightCase','Outdoor_degC','Tlow_degC','Thigh_degC'});
    if w==1, AdaptiveThresholds=A; else, AdaptiveThresholds=[AdaptiveThresholds;A]; end
end
disp(FixedThresholds); disp(AdaptiveThresholds);
if max(abs(tunedFixed(1,:)-[20.4 21.6]))>1e-9 || ...
        max(abs(tunedLookup{1}.low-lookup.low))>1e-9 || ...
        max(abs(tunedLookup{1}.high-lookup.high))>1e-9
    warning('Offline tuning differs from Phase 6A; Experiment A remains the original reference.');
end
writetable(Weights,fullfile(outDir,'phase6b_weights.csv'));

%% 4. Reproduce Phase 6A policies before changing weights
frozen = cell(nSc,nCtrl);
configs={mpcSoftBase,mpcSoft,mpcHardBase,mpcHard};
fprintf('=== Reproducing Phase 6A (56 simulations) ===');
for s=1:nSc
    sc=scenarios(s); ps=scenario_plant(p,sc);
    out=weather_profile(t,sc.weather);
    for c=1:nCtrl
        frozen{s,c}=simulate_policy(c,ps,p,t,out,sc,baseRef, ...
            [20.4 21.6],lookup,configs,seqSoft,steps_per_mpc);
    end
    fprintf('  %s complete',sc.name);
end
baseJ=cellfun(@(r) r.J,frozen);
assert(max(abs(mean(baseJ,1)-[0.99547 0.87699 0.87849 0.9481 0.9481 0.96672 0.9578]))<5e-4, ...
    'Phase 6A mean-J regression failed. Check model and thresholds.');
assert(isequal(cellfun(@(r) r.calls,frozen(1,4:7)),[1008 675 1008 653]), ...
    'Phase 6A nominal call-count regression failed.');

%% 5. Experiment A: frozen-policy re-scoring; Experiment B: redesign
% Both use identical evaluation weather, plant and weight vector within each
% weight case. B optimizes fixed/adaptive thresholds OFFLINE for that case,
% and MPC uses that case's weights ONLINE. Soft penalty rho=5, Np=10,
% dwell constraints and fallback rules are unchanged. Baseline MPC is reused.
% Each output row contains that weight's J and the original baseline J of
% the SAME trajectory. Do not compare raw J values across different weights
% as though they were the same objective.
rows = 2*nW*nSc*nCtrl;
fprintf('\n%d comparison rows (216 distinct executed evaluation runs including baseline; reused rows are re-scored).\n',rows);
Experiment=strings(rows,1); WeightCase=Experiment; Scenario=Experiment; Controller=Experiment;
wE=zeros(rows,1); wT=wE; wS=wE;
Energy_kWh_day=wE; MSE_degC2=wE; RMSE_degC=wE; Switches_day=wE;
Comfort_h_day=wE; WeightedJ=wE; BaselineJ=wE; MPCCalls=nan(rows,1);
FallbackCalls=MPCCalls; DwellViolations=MPCCalls; MinIndoor_degC=wE;
q=0;
for w=1:nW
    rw=baseRef; rw.wE=W(w,1); rw.wT=W(w,2); rw.wS=W(w,3);
    fprintf('=== Weight case %d/%d: %s ===',w,nW,char(weightNames(w)));
    for s=1:nSc
        sc=scenarios(s); ps=scenario_plant(p,sc); out=weather_profile(t,sc.weather);
        for c=1:nCtrl
            old=frozen{s,c};
            % A: no changes to the actual controller trajectories.
            % B: conventional and baseline MPC reuse exactly the same runs.
            if c==1 || (w==1 && c>=4)
                new=old;
            else
                new=simulate_policy(c,ps,p,t,out,sc,rw,tunedFixed(w,:), ...
                    tunedLookup{w},configs,seqSoft,steps_per_mpc);
            end
            rr={old,new}; ex=["A Frozen","B Retuned"];
            for e=1:2
                q=q+1; r=rr{e};
                Experiment(q)=ex(e); WeightCase(q)=weightNames(w);
                Scenario(q)=string(sc.name); Controller(q)=string(names{c});
                wE(q)=rw.wE; wT(q)=rw.wT; wS(q)=rw.wS;
                Energy_kWh_day(q)=r.energy_per_day; MSE_degC2(q)=r.MSE;
                RMSE_degC(q)=r.RMSE; Switches_day(q)=r.switches_per_day;
                Comfort_h_day(q)=r.comfort_hours_per_day;
                MinIndoor_degC(q)=r.min_T;
                WeightedJ(q)=score(r,rw); BaselineJ(q)=score(r,baseRef);
                if c>=4
                    MPCCalls(q)=r.calls; FallbackCalls(q)=r.fallback_calls;
                    DwellViolations(q)=r.dwell_violations;
                end
            end
        end
        fprintf('  %s complete',sc.name);
    end
end
assert(q==rows);
assert(all(DwellViolations(~isnan(DwellViolations))==0));
Results=table(Experiment,WeightCase,Scenario,Controller,wE,wT,wS, ...
    Energy_kWh_day,MSE_degC2,RMSE_degC,Switches_day,Comfort_h_day, ...
    MinIndoor_degC,WeightedJ,BaselineJ,MPCCalls,FallbackCalls,DwellViolations);
writetable(Results,fullfile(outDir,'phase6b_scenario_results.csv'));

%% 6. Equal-scenario-weighted summaries and rankings
Summary=table(); Winners=table();
ex=["A Frozen","B Retuned"];
for e=1:2
    for w=1:nW
        avg=zeros(nCtrl,10);
        for c=1:nCtrl
            i=Results.Experiment==ex(e) & Results.WeightCase==weightNames(w) & ...
                Results.Controller==string(names{c});
            assert(sum(i)==nSc);
            avg(c,:)=[mean(Results.Energy_kWh_day(i)),mean(Results.RMSE_degC(i)), ...
                mean(Results.MSE_degC2(i)),mean(Results.Switches_day(i)), ...
                mean(Results.Comfort_h_day(i)),max(Results.Comfort_h_day(i)), ...
                mean(Results.WeightedJ(i)),max(Results.WeightedJ(i)), ...
                mean(Results.BaselineJ(i)),mean(Results.MPCCalls(i))];
        end
        S=table(repmat(ex(e),nCtrl,1),repmat(weightNames(w),nCtrl,1),string(names(:)), ...
            avg(:,1),avg(:,2),avg(:,3),avg(:,4),avg(:,5),avg(:,6),avg(:,7),avg(:,8),avg(:,9),avg(:,10), ...
            'VariableNames',{'Experiment','WeightCase','Controller','MeanEnergy','MeanRMSE', ...
            'MeanMSE','MeanSwitches','MeanComfort','WorstComfort','MeanJ','WorstJ','MeanBaselineJ','MeanCalls'});
        if isempty(Summary), Summary=S; else, Summary=[Summary;S]; end
        [v,b]=min(S.MeanJ); [z,d]=min(S.WorstJ);
        % Ties are retained (e.g., identical n=1/n=4 trajectories).
        bestMean=strjoin(S.Controller(abs(S.MeanJ-v)<1e-10),' / ');
        bestWorst=strjoin(S.Controller(abs(S.WorstJ-z)<1e-10),' / ');
        Z=table(ex(e),weightNames(w),bestMean,v,bestWorst,z, ...
            'VariableNames',{'Experiment','WeightCase','BestMeanController','BestMeanJ','BestWorstController','BestWorstJ'});
        if isempty(Winners), Winners=Z; else, Winners=[Winners;Z]; end
        fprintf('=== %s | %s ===',char(ex(e)),char(weightNames(w)));
        disp(S(:,{'Controller','MeanEnergy','MeanRMSE','MeanSwitches','MeanComfort','MeanJ','WorstJ','MeanBaselineJ'}));
    end
end
disp(Winners);
writetable(Summary,fullfile(outDir,'phase6b_summary.csv'));
writetable(Winners,fullfile(outDir,'phase6b_winners.csv'));
writetable(FixedThresholds,fullfile(outDir,'phase6b_fixed_thresholds.csv'));
writetable(AdaptiveThresholds,fullfile(outDir,'phase6b_adaptive_thresholds.csv'));

%% 7. Report-ready plots
shortNames={'Conv.','Fixed','Adaptive','Soft n=1','Soft n=4','Hard n=1','Hard n=4'};
% Each panel ranks controllers under ONE common weight vector.
for e=1:2
    fig=figure('Name',char(ex(e)),'Color','w','Position',[100 100 1200 800]);
    for w=1:nW
        subplot(2,2,w); S=Summary(Summary.Experiment==ex(e) & Summary.WeightCase==weightNames(w),:);
        bar([S.MeanJ S.WorstJ]); grid on; ylabel('Normalized J');
        set(gca,'XTick',1:nCtrl,'XTickLabel',shortNames); xtickangle(25);
        title(char(weightNames(w))); legend('Mean J','Worst observed J','Location','best');
    end
    saveas(fig,fullfile(outDir,sprintf('0%d_cost_comparison.png',e)));
end

% Physical effects of retuning, with identical physical units across weights.
fig=figure('Name','Retuned policy physical metrics','Color','w','Position',[100 100 1200 800]);
vars={'MeanEnergy','MeanRMSE','MeanSwitches','MeanComfort'};
labs={'Energy (kWh/day)','RMSE (degC)','Switches/day','Outside comfort (h/day)'};
for k=1:4
    subplot(2,2,k); V=zeros(nCtrl,nW);
    for w=1:nW
        S=Summary(Summary.Experiment=="B Retuned" & Summary.WeightCase==weightNames(w),:);
        V(:,w)=S.(vars{k});
    end
    bar(V); grid on; ylabel(labs{k});
    set(gca,'XTick',1:nCtrl,'XTickLabel',shortNames); xtickangle(25);
    legend(cellstr(weightNames),'Location','best');
end
saveas(fig,fullfile(outDir,'03_retuned_physical_metrics.png'));

% Compare all retuned trajectories under one unchanged scoring function.
fig=figure('Name','Common baseline evaluation of retuned policies','Color','w','Position',[100 100 1100 550]);
V=zeros(nCtrl,nW);
for w=1:nW
    S=Summary(Summary.Experiment=="B Retuned" & Summary.WeightCase==weightNames(w),:);
    V(:,w)=S.MeanBaselineJ;
end
bar(V); grid on; ylabel('Mean J using baseline weights only');
set(gca,'XTick',1:nCtrl,'XTickLabel',shortNames); xtickangle(25);
legend(cellstr(weightNames),'Location','best');
title('Effects of redesign evaluated with a common objective');
saveas(fig,fullfile(outDir,'04_common_baseline_cost.png'));

fig=figure('Name','Offline hysteresis tuning','Color','w','Position',[100 100 1150 500]);
subplot(1,2,1);
plot(1:nW,tunedFixed(:,1),'o-','LineWidth',1.5); hold on;
plot(1:nW,tunedFixed(:,2),'s-','LineWidth',1.5); grid on;
set(gca,'XTick',1:nW,'XTickLabel',cellstr(weightNames)); xtickangle(20);
ylabel('Threshold (degC)'); legend('T low','T high','Location','best'); title('Fixed thresholds');
subplot(1,2,2); hold on;
for w=1:nW
    L=tunedLookup{w}; plot(L.outdoor,L.high-L.low,'o-','LineWidth',1.5);
end
grid on; xlabel('Outdoor temperature (degC)'); ylabel('Dead-band width (degC)');
legend(cellstr(weightNames),'Location','best'); title('Adaptive lookup');
saveas(fig,fullfile(outDir,'05_hysteresis_tuning.png'));

% Direct paired redesign effect: negative = improvement under that weight.
fig=figure('Name','Retuning effect on cost','Color','w','Position',[100 100 1100 550]);
D=zeros(nCtrl,nW);
for w=1:nW
    A=Summary(Summary.Experiment=="A Frozen" & Summary.WeightCase==weightNames(w),:);
    B=Summary(Summary.Experiment=="B Retuned" & Summary.WeightCase==weightNames(w),:);
    D(:,w)=B.MeanJ-A.MeanJ;
end
bar(D); grid on; ylabel('Mean J retuned minus frozen');
set(gca,'XTick',1:nCtrl,'XTickLabel',shortNames); xtickangle(25);
legend(cellstr(weightNames),'Location','best'); title('Paired redesign effect within each objective');
saveas(fig,fullfile(outDir,'06_retuning_effect.png'));

save(fullfile(outDir,'phase6b_results.mat'),'Results','Summary','Winners','Weights', ...
    'FixedThresholds','AdaptiveThresholds','train','lowGrid','highGrid','trainTemps', ...
    'tunedFixed','tunedLookup','p','baseRef','scenarios','names','configs');
fprintf('Saved Phase 6B results and figures to %s',outDir);

%% Additional Phase 6B helper functions
function ps=scenario_plant(p,sc)
    ps=p; ps.R=p.R*sc.R_factor; ps.C=p.C*sc.C_factor; ps.T_initial=sc.T_initial;
end

function r=simulate_policy(c,ps,p,t,out,sc,ref,fixed,lookup,configs,seq,block)
    switch c
        case 1
            r=run_hysteresis(ps,t,out,ref,'fixed',20,22,lookup);
        case 2
            r=run_hysteresis(ps,t,out,ref,'fixed',fixed(1),fixed(2),lookup);
        case 3
            r=run_hysteresis(ps,t,out,ref,'adaptive',NaN,NaN,lookup);
        otherwise
            r=run_mpc_scenario(ps,p,configs{c-3},t,out,sc,seq,block,ref);
    end
end

function J=score(r,ref)
    J=ref.wE*r.energy_per_day/ref.E+ref.wT*r.MSE/ref.MSE+ref.wS*r.switches_per_day/ref.S;
end

function Z=train_grid(p,out,low,high,ref)
    % Vectorized independent thermostats; exact same Euler plant and metrics
    % as Phase 6A (including warm-up boundary switch and evaluation window).
    count=numel(low);
    T=p.T_initial*ones(count,1); u=zeros(count,1);
    N=round((p.warmup_days+p.sim_days)*86400/p.dt);
    first=round(p.warmup_days*86400/p.dt)+1;
    E=zeros(count,1); Err=E; Sw=E;
    for k=1:N
        prev=u;
        u(T<=low)=1; u(T>=high)=0;
        if k>=first
            E=E+u; Err=Err+(T-p.T_ref).^2; Sw=Sw+abs(u-prev);
        end
        T=T+p.dt*((out-T)/(p.R*p.C)+p.P_heater*u/p.C);
    end
    Z=[E*p.P_electric*p.dt/(3.6e6*p.sim_days)/ref.E, ...
        Err/(N-first+1)/ref.MSE, Sw/p.sim_days/ref.S];
end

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

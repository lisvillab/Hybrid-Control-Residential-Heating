%% EECS 563 - PHASE 6C: PHYSICAL MODEL PARAMETER SENSITIVITY
% Standalone MATLAB script; no toolboxes required.
% Extends Phase 6A: one-factor-at-a-time R and C variations.
% n=1 is the baseline (no added dwell restriction beyond the 10-min update).
% Objective and nominal control settings match Phase 6A.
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
mpcSoftBase=mpcSoft; mpcSoftBase.min_dwell_steps=1;
mpcHardBase=mpcHard; mpcHardBase.min_dwell_steps=1;
assert(mpcSoft.Np>mpcSoft.min_dwell_steps);


%% 2. Define independent physical variations and two weather profiles
factors = [0.75 0.875 1 1.125 1.25]';
cases = [factors ones(5,1); ones(4,1) factors(factors~=1)];
weatherNames = ["Daily cycle","Cold snap"];
weatherKinds = {'daily','cold'};
names = ["Conventional","Optimal Fixed","Adaptive", ...
    "Soft MPC n=1","Soft MPC n=4","Hard MPC n=1","Hard MPC n=4"];
mpcs = {mpcSoftBase,mpcSoft,mpcHardBase,mpcHard};
seq = binary_sequences(mpcSoft.Np);
N = round((p.warmup_days+p.sim_days)*86400/p.dt);
t = (0:N)*p.dt;
block = p.dt_mpc/p.dt;
assert(block==round(block));
% true: also test MPC with exact actual R and C, holding all else constant.
runMatched = true;
nMain = size(cases,1)*numel(weatherNames)*numel(names);
nExtra = runMatched*(size(cases,1)-1)*numel(weatherNames)*4;
fprintf('PHASE 6C - PHYSICAL MODEL PARAMETER SENSITIVITY\n');
fprintf('%d primary runs + %d supplementary runs\n',nMain,nExtra);
rows = {};
traces = cell(2,size(cases,1),7);

%% 3. Run unchanged controllers on each actual plant
for w=1:2
    sc.weather=weatherKinds{w}; sc.forecast_bias=0;
    out=weather_profile(t,sc.weather);
    for k=1:size(cases,1)
        rf=cases(k,1); cf=cases(k,2);
        ps=p; ps.R=p.R*rf; ps.C=p.C*cf;
        eqMin=min(out)+ps.R*ps.P_heater;
        fprintf('\n%s | R/R0=%.3f | C/C0=%.3f\n',weatherNames(w),rf,cf);
        for c=1:7
            switch c
                case 1
                    r=run_hysteresis(ps,t,out,ref,'fixed',20,22,lookup);
                case 2
                    r=run_hysteresis(ps,t,out,ref,'fixed',20.4,21.6,lookup);
                case 3
                    r=run_hysteresis(ps,t,out,ref,'adaptive',NaN,NaN,lookup);
                otherwise
                    m=mpcs{c-3};
                    r=run_mpc_scenario(ps,p,m,t,out,sc,seq,block,ref);
            end
            traces{w,k,c}=r;
            rows(end+1,:)=make_row(weatherNames(w),names(c),"Nominal",rf,cf,ps,eqMin,r);
            fprintf('  %-17s E=%7.3f RMSE=%6.3f S=%6.2f Comfort=%6.3f J=%7.4f\n', ...
                names(c),r.energy_per_day,r.RMSE,r.switches_per_day,r.comfort_hours_per_day,r.J);
            % Paired experiment: predictor matches plant, no retuning of
            % objective, horizon, dwell rule or comfort penalty.
            if runMatched && c>=4
                if rf==1 && cf==1
                    rm=r; % reuse nominal result, no duplicate simulation
                else
                    mm=m;
                    mm.a=exp(-mm.dt/(ps.R*ps.C));
                    mm.b=ps.R*ps.P_heater*(1-mm.a);
                    rm=run_mpc_scenario(ps,ps,mm,t,out,sc,seq,block,ref);
                end
                rows(end+1,:)=make_row(weatherNames(w),names(c),"Matched",rf,cf,ps,eqMin,rm);
            end
        end
    end
end
%% 4. Export exact results and identify best controllers
results=cell2table(rows,'VariableNames',{'Weather','Controller','Predictor', ...
    'R_factor','C_factor','R_degC_W','C_J_degC','Tau_h','MinFullOnEquilibrium_degC', ...
    'Energy_kWh_day','MSE_degC2','RMSE_degC','Switches_day','Comfort_h_day', ...
    'MinIndoor_degC','MaxIndoor_degC','Duty_pct','NormalizedJ','MPCCalls', ...
    'FallbackCalls','DwellViolations'});
main=results(results.Predictor=="Nominal",:);
assert(height(main)==nMain);
if runMatched, assert(height(results)==nMain+nExtra+8); end
winnerRows={};
for w=1:2
    for k=1:size(cases,1)
        sub=main(main.Weather==weatherNames(w) & main.R_factor==cases(k,1) & main.C_factor==cases(k,2),:);
        [best,ix]=min(sub.NormalizedJ);
        winnerRows(end+1,:)={weatherNames(w),cases(k,1),cases(k,2),sub.Controller(ix),best};
    end
end
winners=cell2table(winnerRows,'VariableNames',{'Weather','R_factor','C_factor','LowestJ_Controller','LowestJ'});
disp(winners);
nominal=main(main.R_factor==1 & main.C_factor==1,:);
disp(nominal(:,{'Weather','Controller','Energy_kWh_day','RMSE_degC','Switches_day','Comfort_h_day','NormalizedJ'}));
folder='phase6c_outputs';
if ~exist(folder,'dir'), mkdir(folder); end
writetable(results,fullfile(folder,'all_results.csv'));
writetable(main,fullfile(folder,'main_results.csv'));
writetable(winners,fullfile(folder,'lowest_cost_by_case.csv'));
% Check nominal regression against user-reported Phase 6A rounded costs.
expected=[.9939 .8837 .8869 .9398 .9398 .9732 .9578; ...
          1.0525 .9178 .9251 1.0278 1.0278 1.0300 1.0219];
for w=1:2
    actual=nominal.NormalizedJ(nominal.Weather==weatherNames(w));
    if any(abs(actual(:)-expected(w,:)')>0.0005)
        warning('Nominal Phase 6A regression differs; inspect before comparison.');
    end
end

%% 5. Figures: plot both weather profiles, the seven configurations
% Plot normalized cost and the individual physical outcomes independently.
fields={'NormalizedJ','Energy_kWh_day','RMSE_degC','Switches_day','Comfort_h_day'};
ylabs={'Normalized cost J','Energy (kWh/day)','RMSE (degC)','Switches/day','Outside comfort (h/day)'};
colors=lines(7);
for a=1:2
    if a==1, axisLabel='R/R_0 (%)'; factorField='R_factor'; fixedField='C_factor'; label='R';
    else, axisLabel='C/C_0 (%)'; factorField='C_factor'; fixedField='R_factor'; label='C'; end
    for f=1:numel(fields)
        fig=figure('Name',[label ' sensitivity - ' fields{f}],'Color','w','Position',[100 100 1250 520]);
        for w=1:2
            subplot(1,2,w); hold on; grid on;
            for c=1:7
                q=main(main.Weather==weatherNames(w) & main.Controller==names(c) & main.(fixedField)==1,:);
                [x,ix]=sort(q.(factorField));
                y=q.(fields{f});
                plot(100*x,y(ix),'-o','Color',colors(c,:),'LineWidth',1.5,'MarkerSize',5);
            end
            xline(100,':','Nominal'); xlabel(axisLabel); ylabel(ylabs{f});
            title(weatherNames(w)); xticks(100*factors);
            if w==2, legend(names,'Location','bestoutside'); end
        end
        save_plot(fig,folder,[label '_' fields{f}]);
    end
end

%% 6. Matched predictor vs nominal predictor (paired comparison)
if runMatched
    paired={};
    for w=1:2
        for k=1:size(cases,1)
            for c=4:7
                q=results(results.Weather==weatherNames(w) & results.Controller==names(c) & ...
                    results.R_factor==cases(k,1) & results.C_factor==cases(k,2),:);
                nom=q(q.Predictor=="Nominal",:); mat=q(q.Predictor=="Matched",:);
                paired(end+1,:)={weatherNames(w),names(c),cases(k,1),cases(k,2), ...
                    mat.NormalizedJ-nom.NormalizedJ,mat.RMSE_degC-nom.RMSE_degC, ...
                    mat.Switches_day-nom.Switches_day,mat.Comfort_h_day-nom.Comfort_h_day, ...
                    mat.FallbackCalls-nom.FallbackCalls};
            end
        end
    end
    paired=cell2table(paired,'VariableNames',{'Weather','Controller','R_factor','C_factor', ...
        'DeltaJ','DeltaRMSE_degC','DeltaSwitches_day','DeltaComfort_h_day','DeltaFallbackCalls'});
    writetable(paired,fullfile(folder,'matched_minus_nominal.csv'));
    for a=1:2
        if a==1, varying='R_factor'; fixed='C_factor'; lab='R/R_0 (%)'; tag='R';
        else, varying='C_factor'; fixed='R_factor'; lab='C/C_0 (%)'; tag='C'; end
        fig=figure('Name',['Matched predictor - ' tag],'Color','w','Position',[100 100 1250 800]);
        for w=1:2
            for j=1:2
                subplot(2,2,(j-1)*2+w); hold on; grid on;
                for c=4:7
                    q=paired(paired.Weather==weatherNames(w) & paired.Controller==names(c) & paired.(fixed)==1,:);
                    [x,ix]=sort(q.(varying));
                    if j==1, y=q.DeltaJ; else, y=q.DeltaComfort_h_day; end
                    plot(100*x,y(ix),'-o','Color',colors(c,:),'LineWidth',1.5);
                end
                yline(0,':'); xlabel(lab); title(weatherNames(w)); xticks(100*factors);
                if j==1, ylabel('Matched minus nominal J'); else, ylabel('Matched minus nominal comfort (h/day)'); end
                if w==2 && j==1, legend(names(4:7),'Location','bestoutside'); end
            end
        end
        save_plot(fig,folder,['matched_' tag]);
    end
end

%% 7. Heater capacity diagnostic and critical cold-snap trajectories
fig=figure('Name','Heating capacity and critical weather','Color','w','Position',[100 100 1200 750]);
subplot(2,1,1); hold on; grid on;
for w=1:2
    out=weather_profile(t,weatherKinds{w});
    plot(100*factors,min(out)+p.R*factors*p.P_heater,'-o','LineWidth',1.5);
end
yline(p.T_min,'--','Lower comfort limit'); yline(p.T_ref,':','Setpoint');
xlabel('R/R_0 (%)'); ylabel('Full-ON equilibrium at minimum outdoor T (degC)');
title('Steady-state capacity indicator (not a transient feasibility test)');
legend(weatherNames,'Location','best'); xticks(100*factors);
subplot(2,1,2); hold on; grid on;
k=find(cases(:,1)==0.75 & cases(:,2)==1);
for c=1:7
    r=traces{2,k,c};
    plot(r.time,r.T,'Color',colors(c,:),'LineWidth',1.2);
end
yline(p.T_min,'--'); yline(p.T_max,'--');
xlabel('Evaluation time (days)'); ylabel('Indoor temperature (degC)');
title('Cold snap with 25% lower R; nominal controllers');
legend(names,'Location','bestoutside');
save_plot(fig,folder,'capacity_and_cold_snap');
save(fullfile(folder,'phase6c_workspace.mat'),'results','main','winners','p','ref','cases','traces');
fprintf('\nAll Phase 6C results saved to %s\n',folder);

%% Local helper functions
function row=make_row(w,c,model,rf,cf,p,eqMin,r)
    calls=NaN; fb=NaN; dv=NaN;
    if isfield(r,'calls')
        calls=r.calls; fb=r.fallback_calls; dv=r.dwell_violations;
    end
    row={w,c,model,rf,cf,p.R,p.C,p.R*p.C/3600,eqMin,r.energy_per_day, ...
        r.MSE,r.RMSE,r.switches_per_day,r.comfort_hours_per_day,r.min_T,r.max_T, ...
        r.duty_pct,r.J,calls,fb,dv};
end

function save_plot(fig,folder,name)
    savefig(fig,fullfile(folder,[name '.fig']));
    exportgraphics(fig,fullfile(folder,[name '.png']),'Resolution',200);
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

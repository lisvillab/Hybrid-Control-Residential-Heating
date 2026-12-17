%% EECS 563 - PHASE 4B: HYBRID MPC PARAMETER TUNING
% Standalone script. Does not overwrite Phase 4.
% Uses the same 1-minute Euler plant and 10-minute exact MPC prediction.
% No Optimization Toolbox required.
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

%% 2. Tuning settings
% Increasing Np exponentially increases enumeration time: 2^Np.
Np_candidates = [4 6];
wS_candidates = [0.2 0.6 1.2];
min_dwell_minutes_candidates = [0 20 40];

% Other prediction weights retained from Phase 4.
mpc.wT = 0.4;
mpc.wE = 0.4;
mpc.wV = 5.0;
mpc.error_scale = 1;

% A soft comfort penalty is added ONLY when selecting configurations.
% This does not change the Phase 3B comparison objective J.
selection_comfort_weight = 2.0;  % penalty per h/day outside comfort

%% 3. Common time and outdoor temperature (identical across trials)
steps_per_mpc = round(p.dt_mpc/p.dt);
assert(abs(steps_per_mpc*p.dt-p.dt_mpc) < 1e-9, ...
    'MPC update interval must be a multiple of plant step.');
assert(all(mod(min_dwell_minutes_candidates*60,p.dt_mpc)==0), ...
    'Dwell times must be multiples of the MPC update interval.');
total_days = p.warmup_days + p.sim_days;
t = 0:p.dt:(total_days*24*3600);
T_out = 2 + 8*sin(2*pi*(t/3600)/24);

%% 4. Grid search
nTrials = numel(Np_candidates)*numel(wS_candidates)* ...
    numel(min_dwell_minutes_candidates);
trial = 0;
Trial = (1:nTrials)';
NpCol = zeros(nTrials,1); wSCol = zeros(nTrials,1);
DwellCol = zeros(nTrials,1); ECol = zeros(nTrials,1);
RMSECol = zeros(nTrials,1); MSECol = zeros(nTrials,1);
SwitchCol = zeros(nTrials,1); ComfortCol = zeros(nTrials,1);
JCol = zeros(nTrials,1); ScoreCol = zeros(nTrials,1);
RuntimeCol = zeros(nTrials,1);

fprintf('PHASE 4B - MPC PARAMETER TUNING\n');
fprintf('Grid search: %d configurations\n',nTrials);
fprintf('Evaluation: %d days + %d warm-up day\n\n', ...
    p.sim_days,p.warmup_days);

for Np = Np_candidates
    mpc.Np = Np;
    mpc.dt = p.dt_mpc;
    mpc.a = exp(-mpc.dt/(p.R*p.C));
    mpc.b = p.R*p.P_heater*(1-mpc.a);
    mpc.energy_scale = p.P_electric*mpc.dt/3.6e6;
    sequences = make_binary_sequences(Np);

    for wS = wS_candidates
        mpc.wS = wS;
        for dwell_min = min_dwell_minutes_candidates
            trial = trial + 1;
            mpc.min_dwell_steps = round(dwell_min*60/mpc.dt);
            runStart = tic;
            r = run_mpc(p,mpc,t,T_out,sequences,steps_per_mpc,ref);
            RuntimeCol(trial) = toc(runStart);
            NpCol(trial) = Np;
            wSCol(trial) = wS;
            DwellCol(trial) = dwell_min;
            ECol(trial) = r.energy_per_day;
            RMSECol(trial) = r.RMSE;
            MSECol(trial) = r.MSE;
            SwitchCol(trial) = r.switches_per_day;
            ComfortCol(trial) = r.comfort_hours_per_day;
            JCol(trial) = r.J;
            ScoreCol(trial) = r.J + ...
                selection_comfort_weight*r.comfort_hours_per_day;
            fprintf('%2d/%2d | Np=%d | wS=%4.1f | dwell=%2d min | ', ...
                trial,nTrials,Np,wS,dwell_min);
            fprintf('E=%6.3f | RMSE=%.4f | switches=%6.2f | J=%.4f\n', ...
                r.energy_per_day,r.RMSE,r.switches_per_day,r.J);
        end
    end
end

Results = table(Trial,NpCol,wSCol,DwellCol,ECol,RMSECol, ...
    MSECol,SwitchCol,ComfortCol,JCol,ScoreCol,RuntimeCol, ...
    'VariableNames',{'Trial','Np','SwitchWeight','MinDwell_min', ...
    'Energy_kWh_day','RMSE_degC','MSE_degC2','Switches_day', ...
    'Comfort_h_day','NormalizedJ','SelectionScore','Runtime_s'});
Results = sortrows(Results,'SelectionScore');

%% 5. Re-run the best configuration and the original Phase 4 setup
best = Results(1,:);
mpc.Np = best.Np;
mpc.dt = p.dt_mpc;
mpc.wS = best.SwitchWeight;
mpc.min_dwell_steps = round(best.MinDwell_min*60/mpc.dt);
mpc.a = exp(-mpc.dt/(p.R*p.C));
mpc.b = p.R*p.P_heater*(1-mpc.a);
mpc.energy_scale = p.P_electric*mpc.dt/3.6e6;
bestRun = run_mpc(p,mpc,t,T_out, ...
    make_binary_sequences(mpc.Np),steps_per_mpc,ref);
bestMPC = mpc;

baseMPC = mpc;
baseMPC.Np = 6;
baseMPC.wS = 0.2;
baseMPC.min_dwell_steps = 0;
baseMPC.a = exp(-baseMPC.dt/(p.R*p.C));
baseMPC.b = p.R*p.P_heater*(1-baseMPC.a);
baseRun = run_mpc(p,baseMPC,t,T_out, ...
    make_binary_sequences(baseMPC.Np),steps_per_mpc,ref);

fprintf('\n=== TOP 10 CONFIGURATIONS (LOWER SCORE IS BETTER) ===\n');
disp(Results(1:min(10,height(Results)),:));
fprintf('\n=== SELECTED CONFIGURATION ===\n');
fprintf('Np = %d steps (%.0f minutes)\n',bestMPC.Np, ...
    bestMPC.Np*bestMPC.dt/60);
fprintf('Switch penalty wS = %.2f\n',bestMPC.wS);
fprintf('Minimum ON/OFF duration = %.0f minutes\n', ...
    bestMPC.min_dwell_steps*bestMPC.dt/60);
fprintf('\n%-22s %12s %12s\n','Metric','Original MPC','Tuned MPC');
fprintf('%-22s %12.3f %12.3f\n','Energy [kWh/day]', ...
    baseRun.energy_per_day,bestRun.energy_per_day);
fprintf('%-22s %12.4f %12.4f\n','RMSE [degC]', ...
    baseRun.RMSE,bestRun.RMSE);
fprintf('%-22s %12.3f %12.3f\n','Switches/day', ...
    baseRun.switches_per_day,bestRun.switches_per_day);
fprintf('%-22s %12.4f %12.4f\n','Comfort [h/day]', ...
    baseRun.comfort_hours_per_day,bestRun.comfort_hours_per_day);
fprintf('%-22s %12.4f %12.4f\n','Normalized J',baseRun.J,bestRun.J);

%% 6. Four-controller comparison + tuned MPC
names = {'Conventional','Optimal Fixed','Adaptive', ...
    'Original MPC','Tuned MPC'};
energy = [45.276,45.314,45.829,baseRun.energy_per_day, ...
    bestRun.energy_per_day];
rmse = [0.5808,0.3500,0.3758,baseRun.RMSE,bestRun.RMSE];
switches = [7.857,13.143,12.286,baseRun.switches_per_day, ...
    bestRun.switches_per_day];
% Recalculate previous J values using their reported rounded metrics,
% the SAME fixed normalization and MSE = RMSE^2.
J_all = ref.wE*(energy/ref.E) + ...
    ref.wT*((rmse.^2)/ref.MSE) + ref.wS*(switches/ref.S);
Comparison = table(string(names(:)),energy(:),rmse(:), ...
    switches(:),J_all(:), ...
    'VariableNames',{'Controller','Energy_kWh_day','RMSE_degC', ...
    'Switches_day','NormalizedJ'});
fprintf('\n=== CONTROLLER COMPARISON ===\n');
disp(Comparison);

%% 7. Plots (all vectors explicitly dimension-matched)
figure('Name','Phase 4B - Indoor Temperature');
plot(baseRun.time,baseRun.T,'Color',[0.6 0.6 0.6], ...
    'LineWidth',0.8); hold on;
plot(bestRun.time,bestRun.T,'b','LineWidth',1.1);
yline(p.T_ref,'k--','Reference');
yline(p.T_min,'r:','Min comfort');
yline(p.T_max,'r:','Max comfort');
xlabel('Evaluation time [days]'); ylabel('Indoor T [degC]');
title('Original vs Tuned Hybrid MPC');
legend('Original MPC','Tuned MPC','Reference', ...
    'Minimum comfort','Maximum comfort','Location','best');
grid on;

figure('Name','Phase 4B - Heater State (First Day)');
firstDay = bestRun.time_u <= 1;
stairs(bestRun.time_u(firstDay),bestRun.u(firstDay),'LineWidth',1);
xlabel('Evaluation time [days]'); ylabel('Heater state');
yticks([0 1]); yticklabels({'OFF','ON'}); ylim([-0.1 1.1]);
title('Tuned MPC - Heater ON/OFF (First Evaluation Day)'); grid on;

figure('Name','Phase 4B - Performance Comparison');
subplot(3,1,1); bar(energy); ylabel('kWh/day');
title('Average Daily Energy'); grid on;
set(gca,'XTick',1:numel(names),'XTickLabel',names);
subplot(3,1,2); bar(rmse); ylabel('RMSE [degC]');
title('Temperature Tracking Error'); grid on;
set(gca,'XTick',1:numel(names),'XTickLabel',names);
subplot(3,1,3); bar(switches); ylabel('Events/day');
title('Daily Switching Frequency'); grid on;
set(gca,'XTick',1:numel(names),'XTickLabel',names);

figure('Name','Phase 4B - Objective Comparison');
bar(J_all); ylabel('Normalized J');
title('Comparison Using the Same Phase 3B Objective');
set(gca,'XTick',1:numel(names),'XTickLabel',names); grid on;

%% 8. Save outputs
writetable(Results,'phase4b_tuning_results.csv');
writetable(Comparison,'phase4b_controller_comparison.csv');
save('phase4b_tuning_results.mat','Results','Comparison', ...
    'bestRun','baseRun','bestMPC','baseMPC','p','ref');
fprintf('\nSaved phase4b_tuning_results.mat and both CSV tables.\n');

%% =============================================================
% LOCAL FUNCTIONS
%% =============================================================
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
    for k = 1:(N-1)
        if mod(k-1,steps_per_mpc)==0
            forecast = zeros(1,mpc.Np);
            for j = 1:mpc.Np
                future_time = t(k)+(j-1)*mpc.dt;
                forecast(j) = 2+8*sin(2*pi*future_time/(24*3600));
            end
            new_state = solve_mpc_dwell(T(k),heater_state, ...
                elapsed_steps,forecast,sequences,p,mpc);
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
    r.J = ref.wE*(r.energy_per_day/ref.E) + ...
        ref.wT*(r.MSE/ref.MSE) + ...
        ref.wS*(r.switches_per_day/ref.S);
end

function u_opt = solve_mpc_dwell(T0,u_previous,elapsed_steps, ...
    T_forecast,sequences,p,mpc)
    J_best = inf;
    u_opt = u_previous;
    for s = 1:size(sequences,1)
        sequence = sequences(s,:);
        T_pred = T0;
        u_prev = u_previous;
        age = elapsed_steps;
        J_candidate = 0;
        feasible = true;
        for j = 1:mpc.Np
            u_next = sequence(j);
            if u_next~=u_prev
                if age < mpc.min_dwell_steps
                    feasible = false;
                    break;
                end
                age = 0;
            end
            T_pred = mpc.a*T_pred + ...
                (1-mpc.a)*T_forecast(j) + mpc.b*u_next;
            J_T = ((T_pred-p.T_ref)/mpc.error_scale)^2;
            J_E = u_next;  % equals normalized energy per step
            J_S = abs(u_next-u_prev);
            violation = max([p.T_min-T_pred,T_pred-p.T_max,0]);
            J_V = (violation/mpc.error_scale)^2;
            J_candidate = J_candidate + mpc.wT*J_T + ...
                mpc.wE*J_E + mpc.wS*J_S + mpc.wV*J_V;
            age = age+1;
            u_prev = u_next;
        end
        if feasible && J_candidate<J_best
            J_best = J_candidate;
            u_opt = sequence(1);
        end
    end
end

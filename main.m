
%% EECS 563 Term Project
% Phase 1: Thermal Model and Fixed-Hysteresis Controller
clear; clc; close all;

%% 1. Simulation parameters
dt = 60;                 % Sampling interval [s]
sim_hours = 24;          % Simulation duration [h]
t = 0:dt:sim_hours*3600;
N = length(t);

%% 2. Thermal model parameters
R = 0.01;                % Thermal resistance [degC/W]
C = 1e7;                 % Thermal capacitance [J/degC]
P_heater = 2000;         % Heater thermal power [W]
P_electric = 2000;       % Heater electrical power [W]

T_out = 5;               % Outdoor temperature [degC]
T_initial = 21;          % Initial indoor temperature [degC]

%% 3. Fixed hysteresis thresholds
T_low = 20;              % Heater turns ON [degC]
T_high = 22;             % Heater turns OFF [degC]

%% 4. Initialize variables
T = zeros(1,N);
u = zeros(1,N);
energy_kWh = zeros(1,N);

T(1) = T_initial;
u(1) = 0;                % Heater initially OFF

%% 5. Simulation
for k = 1:N-1

    % Fixed-hysteresis switching logic
    if T(k) <= T_low
        u(k) = 1;
    elseif T(k) >= T_high
        u(k) = 0;
    elseif k > 1
        u(k) = u(k-1);
    end

    % Thermal dynamics (Forward Euler)
    dTdt = (T_out-T(k))/(R*C) ...
           + (P_heater/C)*u(k);

    T(k+1) = T(k) + dt*dTdt;

    % Cumulative electrical energy consumption
    energy_kWh(k+1) = energy_kWh(k) ...
        + P_electric*u(k)*dt/3.6e6;
end

% Final recorded heater state
u(N) = u(N-1);

%% 6. Performance metrics
switching_events = sum(abs(diff(u)));
total_energy = energy_kWh(end);

comfort_violation = sum( ...
    (T < T_low) | (T > T_high)) * dt/3600;

fprintf('Total energy: %.3f kWh\n', total_energy);
fprintf('Switching events: %d\n', switching_events);
fprintf('Comfort violation: %.3f hours\n', comfort_violation);
fprintf('Minimum temperature: %.3f degC\n', min(T));
fprintf('Maximum temperature: %.3f degC\n', max(T));

%% 7. Plot results
time_hours = t/3600;

figure('Name','Fixed Hysteresis Simulation');

subplot(3,1,1)
plot(time_hours,T,'b','LineWidth',1.5);
hold on;
yline(T_low,'r--','Lower threshold');
yline(T_high,'r--','Upper threshold');
grid on;
ylabel('Temperature [degC]');
title('Indoor Temperature');

subplot(3,1,2)
stairs(time_hours,u,'LineWidth',1.5);
grid on;
ylabel('Heater State');
ylim([-0.1 1.1]);
yticks([0 1]);
yticklabels({'OFF','ON'});
title('Heater ON/OFF');

subplot(3,1,3)
plot(time_hours,energy_kWh,'LineWidth',1.5);
grid on;
xlabel('Time [hours]');
ylabel('Energy [kWh]');
title('Cumulative Energy Consumption');


%% Additional performance metrics

T_ref = 21;  % Desired temperature [degC]

% Mean absolute temperature error
MAE = mean(abs(T - T_ref));

% Root mean square temperature error
RMSE = sqrt(mean((T - T_ref).^2));

% Heater duty cycle
duty_cycle = mean(u(1:end-1)) * 100;

fprintf('\nAdditional metrics:\n');
fprintf('Mean absolute error: %.4f degC\n', MAE);
fprintf('RMSE: %.4f degC\n', RMSE);
fprintf('Heater duty cycle: %.2f %%\n', duty_cycle);

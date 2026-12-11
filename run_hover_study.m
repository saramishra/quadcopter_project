function [summary, trials] = run_hover_study(outputDir)
% Compare simulated quadcopter hover controllers over paired noise trials.
if nargin == 0
    outputDir = fullfile(fileparts(mfilename('fullpath')), 'results');
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end

% State: [x vx y vy z vz roll p pitch q yaw r] in SI units.
% Input: [thrust relative to hover; roll, pitch and yaw torque].
mass = 3;
g = 9.81;
inertia = [0.0820, 0.0845, 0.1377];
hoverThrust = mass * g;
dt = 0.01;
t = 0:dt:10;
steps = numel(t) - 1;
trialCount = 30;
random = RandStream('mt19937ar', 'Seed', 2026);
lower = [-hoverThrust; -20; -20; -10];
upper = [150 - hoverThrust; 20; 20; 10];

A = zeros(12);
A(sub2ind(size(A), 1:2:11, 2:2:12)) = 1;
A(2,9) = g;
A(4,7) = -g;
B = zeros(12,4);
B([6,8,10,12],:) = diag(1 ./ [mass, inertia]);
E = zeros(12,6);
E(2:2:12,:) = eye(6);  % linear and angular acceleration disturbances
C = eye(12);
C = C(1:2:11,:);     % position and Euler angles are measured
transition = expm([A, B, E; zeros(10,22)] * dt);
Ad = transition(1:12,1:12);
Bd = transition(1:12,13:16);
Ed = transition(1:12,17:22);
Q = diag([10 5 10 5 800 80 500 50 500 50 200 30]);
R = diag([0.1 0.5 0.5 1]);
K = lqr_gain(A, B, Q, R);
assert(max(abs(eig(Ad - Bd*K))) < 1, ...
    'The sampled, unsaturated LQR is unstable.');
assert(rank([C; C*Ad]) == 12, 'The sampled state model is unobservable.');

% Paired trials share the same injected noise for every controller.
accelStd = [0.12; 0.12; 0.10; 0.04; 0.04; 0.04];
sensorStd = [0.06; 0.06; 0.04; 0.008; 0.008; 0.012];
W = Ed * diag(accelStd.^2) * Ed';
V = diag(sensorStd.^2);
filterGain = kalman_gains(Ad, C, W, V, numel(t));
wind = [0.05*sin(2*t); 0.05*cos(1.5*t); 0.02*sin(t); ...
    0.01*sin(3*t); 0.01*cos(2*t); zeros(size(t))];

scenarioNames = ["Mild", "Moderate", "Strong"];
controllerNames = ["Open loop", "Cascaded PID + KF", "Full-state LQR", "LQG"];
initial = zeros(12,3);
initial([5,7,9,11],:) = [0.5 1 1.5; 0.10 0.20 0.30; ...
    -0.07 -0.14 -0.21; 0.04 0.08 0.12];
rowCount = numel(scenarioNames) * trialCount * numel(controllerNames);
metrics = zeros(rowCount,7);
scenarioColumn = strings(rowCount,1);
controllerColumn = strings(rowCount,1);
trialColumn = zeros(rowCount,1);
example = zeros(12,numel(t),4);
row = 0;

for s = 1:numel(scenarioNames)
    for trial = 1:trialCount
        disturbance = wind(:,1:steps) + accelStd .* randn(random,6,steps);
        sensorNoise = sensorStd .* randn(random,6,numel(t));
        for controller = 1:numel(controllerNames)
            [states, commands, saturated, posEstimateRMSE] = simulate( ...
                controller, initial(:,s), Ad, Bd, Ed, C, K, filterGain, ...
                disturbance, sensorNoise, lower, upper, dt, g);
            horizontal = vecnorm(states([1,3],:));
            altitude = states(5,:);
            angles = states([7,9,11],:);
            inputScale = max(abs(lower),abs(upper));
            row = row + 1;
            scenarioColumn(row) = scenarioNames(s);
            controllerColumn(row) = controllerNames(controller);
            trialColumn(row) = trial;
            metrics(row,:) = [sqrt(mean(horizontal.^2)), horizontal(end), ...
                sqrt(mean(altitude.^2)), rad2deg(sqrt(mean(angles(:).^2))), ...
                100*mean(saturated), dt*sum((commands./inputScale).^2,'all'), ...
                posEstimateRMSE];
            if s == 2 && trial == 1
                example(:,:,controller) = states;
            end
        end
    end
end
assert(all(isfinite(metrics(:,1:6)),'all'), 'Simulation diverged.');
assert(all(example(:,1,:) == initial(:,2),'all'), 'Initial state misaligned.');

metricNames = {'HorizontalRMSE_m','FinalHorizontal_m','AltitudeRMSE_m', ...
    'AttitudeRMSE_deg','SaturatedSamples_pct','NormalizedEffort_s', ...
    'PositionEstimateRMSE_m'};
trials = [table(scenarioColumn,controllerColumn,trialColumn, ...
    'VariableNames',{'Scenario','Controller','Trial'}), ...
    array2table(metrics,'VariableNames',metricNames)];
summary = groupsummary(trials,{'Scenario','Controller'},'mean',metricNames);
summary.P95HorizontalRMSE_m = zeros(height(summary),1);
for j = 1:height(summary)
    mask = trials.Scenario == summary.Scenario(j) & ...
        trials.Controller == summary.Controller(j);
    sorted = sort(trials.HorizontalRMSE_m(mask));
    summary.P95HorizontalRMSE_m(j) = sorted(ceil(0.95*numel(sorted)));
end
writetable(trials,fullfile(outputDir,'trials.csv'));
writetable(summary,fullfile(outputDir,'summary.csv'));
plot_example(t, example, controllerNames, outputDir);
disp(summary(:,{'Scenario','Controller','mean_HorizontalRMSE_m', ...
    'P95HorizontalRMSE_m','mean_FinalHorizontal_m','mean_AltitudeRMSE_m', ...
    'mean_AttitudeRMSE_deg'}));
end

function K = lqr_gain(A,B,Q,R)
% Continuous LQR via the stable subspace of the Hamiltonian matrix.
n = size(A,1);
G = B * (R \ B');
[vectors, values] = eig([A, -G; -Q, -A'],'vector');
stable = vectors(:,real(values) < -1e-9);
assert(size(stable,2) == n && rcond(stable(1:n,:)) > 1e-12, ...
    'Could not isolate the stable Riccati subspace.');
P = real(stable(n+1:end,:) / stable(1:n,:));
P = (P + P')/2;
assert(norm(A'*P + P*A - P*G*P + Q,'fro') < 1e-6 * norm(Q,'fro'), ...
    'Riccati solution failed its residual check.');
K = R \ (B'*P);
end

function gains = kalman_gains(A,C,W,V,samples)
% Covariance and gain depend only on the model, so compute them once.
n = size(A,1);
P = eye(n);
I = eye(n);
gains = zeros(n,size(C,1),samples);
for k = 1:samples
    L = (P*C') / (C*P*C' + V);
    gains(:,:,k) = L;
    update = I - L*C;
    P = A*(update*P*update' + L*V*L')*A' + W;
end
end

function [x,u,saturated,estimateRMSE] = simulate(controller,x0,A,B,E,C,K,gains, ...
    disturbance,sensorNoise,lower,upper,dt,g)
samples = size(sensorNoise,2);
x = zeros(12,samples);
x(:,1) = x0;
u = zeros(4,samples-1);
saturated = false(1,samples-1);
usesFilter = controller == 2 || controller == 4;
prior = zeros(12,1);
positionErrorSq = 0;
altitudeIntegral = 0;

for k = 1:samples
    state = x(:,k);
    if usesFilter
        y = C*state + sensorNoise(:,k);
        estimated = prior + gains(:,:,k)*(y-C*prior);
        positionErrorSq = positionErrorSq + sum((state([1,3,5])-estimated([1,3,5])).^2);
    end
    if k == samples
        break
    end

    switch controller
        case 1
            requested = zeros(4,1);
        case 2
            % Horizontal PD sets roll/pitch references. Rate damping uses
            % estimated rates, which avoids a finite-difference startup kick.
            ax = -0.9*estimated(1) - 1.5*estimated(2);
            ay = -0.9*estimated(3) - 1.5*estimated(4);
            tilt = max(-0.20,min(0.20,[-ay; ax]/g));
            zError = -estimated(5);
            candidateIntegral = altitudeIntegral + dt*zError;
            thrustPD = 24*zError - 15*estimated(6);
            thrust = thrustPD + 2*candidateIntegral;
            if (thrust >= lower(1) && thrust <= upper(1)) || ...
                (thrust < lower(1) && zError > 0) || ...
                (thrust > upper(1) && zError < 0)
                altitudeIntegral = candidateIntegral;
            end
            requested = [thrustPD + 2*altitudeIntegral; ...
                4.5*(tilt - estimated([7,9])) - 1.15*estimated([8,10]); ...
                -4*estimated(11) - 1.2*estimated(12)];
        case 3
            requested = -K*state;
        case 4
            requested = -K*estimated;
    end
    applied = max(lower,min(upper,requested));
    u(:,k) = applied;
    saturated(k) = any(applied ~= requested);
    x(:,k+1) = A*state + B*applied + E*disturbance(:,k);
    if usesFilter
        prior = A*estimated + B*applied;
    end
end
estimateRMSE = NaN;
if usesFilter
    estimateRMSE = sqrt(positionErrorSq/samples);
end
end

function plot_example(t,states,labels,outputDir)
fig = figure('Theme','light','Color','w','Position',[100 100 1050 680]);
layout = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
title(layout,'Quadcopter hover recovery | Moderate disturbance, trial 1');
colors = [0.42 0.45 0.49; 0.83 0.34 0.10; 0.00 0.35 0.70; 0.08 0.53 0.39];
for panel = 1:4
    ax = nexttile(layout);
    hold(ax,'on');
    for j = 1:numel(labels)
        x = states(:,:,j);
        switch panel
            case 1
                if j == 1
                    continue
                end
                trace = vecnorm(x([1,3],:));
            case 2
                trace = x(5,:);
            case 3
                trace = rad2deg(x(7,:));
            case 4
                trace = rad2deg(x(9,:));
        end
        plot(ax,t,trace,'Color',colors(j,:),'LineWidth',1.6,'DisplayName',labels(j));
    end
    yLabels = ["Horizontal error (m)","Altitude offset (m)", ...
        "Roll (deg)","Pitch (deg)"];
    ylabel(ax,yLabels(panel));
    xlabel(ax,'Time (s)');
    grid(ax,'on');
    if panel == 1
        title(ax,'Feedback controllers');
    elseif panel == 2
        legend(ax,'Location','best');
    end
end
exportgraphics(fig,fullfile(outputDir,'moderate_recovery.png'),'Resolution',160);
end

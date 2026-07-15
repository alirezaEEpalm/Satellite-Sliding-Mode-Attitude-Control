%% Satellite Attitude Control using Sliding Mode Control (SMC)
% Quaternion kinematics + rigid body dynamics
% Switchable discontinuous term: sign or sat
clear; clc; close all;

%% =========================
%  1) tune parameters
% =========================

% Inertia matrix [kg*m^2]
J = [6540.0   80.2   -415.8;
      80.2  6437.0    469.3;
     -415.8   469.3  7610.0];

% J = diag([6540, 6437, 7610])/1000;
% Initial angular velocity [deg/s] -> converted to rad/s
omega0_deg = [0.1979; 0.5235; 0.4151];
omega0 = deg2rad(omega0_deg);

% Initial quaternion [scalar-first]
q0 = [0.9364; 0.1932; 0.2027; 0.2113];
q0 = q0 / norm(q0);   % normalize

% Desired attitude quaternion [scalar-first]
% You can change this to any unit quaternion
qd = [sqrt(2); 0; sqrt(2); 0];
qd = qd / norm(qd);

% Desired angular velocity
omega_d = [0; 0; 0];

% Sliding surface gain (positive diagonal)
lambda = diag([0.1, 0.1, 0.1]);

% Linear reaching gain (positive diagonal)
K = diag([200, 200, 200]);

% Switching gain for robust term
rho = diag([1, 1, 1]);

% Boundary layer thickness for sat (vector or scalar)
phi = [0.002; 0.002; 0.002];

% Choose discontinuous function:
% 'sign' -> ideal SMC
% 'sat'  -> reduced chattering
switchType = 'sat';

% Disturbance torque settings
useDisturbance = true;
distAmp = [2e-4; -1.5e-4; 1e-4];   % constant part [N*m]
distSinAmp = [1e-4; 1e-4; 1e-4];    % sinusoidal amplitude [N*m]
distSinFreq = [0.02; 0.03; 0.025];   % [rad/s]

% Simulation settings
tEnd = 200;           % seconds
dt = 0.1;              % integration step
t = 0:dt:tEnd;

% Optional actuator/saturation limit for analysis only
uMax = [5; 5; 5];  % [N*m]

%% =========================
%  2) Preallocation
% =========================
N = numel(t);

q = zeros(4, N);
omega = zeros(3, N);
s = zeros(3, N);
u = zeros(3, N);
tauDist = zeros(3, N);
qErr = zeros(4, N);

q(:,1) = q0;
omega(:,1) = omega0;

%% =========================
%  3) Main simulation loop
% =========================
for k = 1:N-1
    tk = t(k);

    % Current states
    qk = q(:,k);
    wk = omega(:,k);

    % Ensure quaternion normalization
    qk = qk / norm(qk);

    % Quaternion error: qe = qd^{-1} ⊗ q
    qe = quatMultiply(quatConj(qd), qk);

    % Optional sign convention to avoid unwinding
    % Force scalar part nonnegative
    if qe(1) < 0
        qe = -qe;
    end

    qErr(:,k) = qe;

    % Quaternion vector part used in sliding surface
    qev = qe(2:4);
    qe0 = qe(1);
    % Quaternion kinematics
    qv = qk(2:4);
    q0s = qk(1);
    qdot0 = -0.5 * (qv.' * wk);
    qdotv =  0.5 * (q0s*eye(3) + skew3(qv)) * wk;

    % Equivalent to qdot
    qdot = [qdot0; qdotv];

    % Sliding surface
    s(:,k) = wk - omega_d + lambda * qev;

    % Disturbance torque
    if useDisturbance
        tauDist(:,k) = distAmp + distSinAmp .* sin(distSinFreq * tk);
    else
        tauDist(:,k) = zeros(3,1);
    end

    % Discontinuous term selection
    switch lower(switchType)
        case 'sign'
            sigma = sign(s(:,k));
        case 'sat'
            sigma = satVec(s(:,k), phi);
        otherwise
            error('switchType must be either "sign" or "sat".');
    end

    % Control law:
    % u = omega^x J omega - J*lambda*qev_dot - K*s - rho*discont
    %
    % Here qev_dot is derived from quaternion kinematics.
    % For stability analysis, this is consistent with the design flow.
    % qev_dot = qdot(2:4);
    qev_dot = 0.5 * (qe0*eye(3) + skew3(qev))*wk;
    u(:,k) = skew3(wk) * J * wk ...
             - J * lambda * qev_dot ...
             - K * s(:,k) ...
             - rho * sigma;
    

    % Optional control saturation for analysis
    u(:,k) = min(max(u(:,k), -uMax), uMax);

    % Rigid-body dynamics
    wdot = J \ (-skew3(wk) * J * wk + u(:,k) + tauDist(:,k));

    % Integrate (Euler)
    omega(:,k+1) = wk + dt * wdot;
    q(:,k+1) = qk + dt * qdot;

    % Renormalize quaternion
    q(:,k+1) = q(:,k+1) / norm(q(:,k+1));
end

% Final values for plotting convenience
qe = quatMultiply(quatConj(qd), q(:,end));
if qe(1) < 0
    qe = -qe;
end
qErr(:,end) = qe;
s(:,end) = omega(:,end) - omega_d + lambda * qe(2:4);

if useDisturbance
    tauDist(:,end) = distAmp + distSinAmp .* sin(distSinFreq * t(end));
end

%% =========================
%  4) Post-processing
% =========================
q0_hist = q(1,:);
qv_hist = q(2:4,:);
omega_deg = rad2deg(omega);

% Quaternion error angle [deg]
qe_scalar = qErr(1,:);
qe_vec = qErr(2:4,:);
attErrAngle = 2 * acos(max(min(qe_scalar,1),-1));   % rad
attErrAngle_deg = rad2deg(attErrAngle);


%% =========================
%  5) Plots
% ==========================
%% =========================
%  5.A) Phase portraits: omega_j vs qev_j
% =========================
qev_hist = qErr(2:4, :);   % quaternion error vector history
omega_hist = omega;        % rad/s

figure('Name', 'Phase Portraits', 'Color', 'w');
tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

axisLabels = {'x', 'y', 'z'};

for j = 1:3
    nexttile;
    hold on; grid on; box on;

    % Trajectory in phase plane
    plot(qev_hist(j, :), omega_hist(j, :), 'b', 'LineWidth', 1.8);

    % Mark start and end points
    plot(qev_hist(j, 1), omega_hist(j, 1), 'go', ...
        'MarkerFaceColor', 'g', 'MarkerSize', 6);
    plot(qev_hist(j, end), omega_hist(j, end), 'ro', ...
        'MarkerFaceColor', 'r', 'MarkerSize', 6);

    % Sliding line: s_j = omega_j + lambda_j*qev_j = 0
    qmin = min(qev_hist(j, :));
    qmax = max(qev_hist(j, :));
    qpad = 0.1 * max(1e-6, qmax - qmin);
    qline = linspace(qmin - qpad, qmax + qpad, 200);

    lambda_j = lambda(j, j);
    omega_slide = -lambda_j * qline;

    plot(qline, omega_slide, 'k--', 'LineWidth', 1.5);

    xlabel(sprintf('q_{ev,%s}', axisLabels{j}));
    ylabel(sprintf('\\omega_{%s} [rad/s]', axisLabels{j}));
    title(sprintf('Axis %s', upper(axisLabels{j})));

    legend('Trajectory', 'Start', 'End', 'Sliding line: s_j=0', ...
        'Location', 'best');
end

%% =========================
%  5.B) Combined plots (2x2)
% =========================
figure('Color', 'w', ...
       'Name', 'Satellite Attitude Control Results', ...
       'Position', [50, 50, 1400, 900]);

colors = lines(4);   % nice distinct colors

% -------------------------------------------------
% 1) Quaternion components
% -------------------------------------------------
subplot(2,2,1);
hold on; grid on; box on;

for i = 1:4
    plot(t, q(i,:), 'LineWidth', 1.5, 'Color', colors(i,:));
end

title('Quaternion Components');
xlabel('Time [s]');
ylabel('q_i');
legend({'q_0', 'q_1', 'q_2', 'q_3'}, 'Location', 'best');

% -------------------------------------------------
% 2) Angular velocity components
% -------------------------------------------------
subplot(2,2,2);
hold on; grid on; box on;

for i = 1:3
    plot(t, omega_deg(i,:), 'LineWidth', 1.5, 'Color', colors(i,:));
end

title('Angular Velocity Components');
xlabel('Time [s]');
ylabel('\omega_i [deg/s]');
legend({'\omega_x', '\omega_y', '\omega_z'}, 'Location', 'best');

% -------------------------------------------------
% 3) Sliding surface components
% -------------------------------------------------
subplot(2,2,3);
hold on; grid on; box on;

for i = 1:3
    plot(t, s(i,:), 'LineWidth', 1.5, 'Color', colors(i,:));
end

title('Sliding Surface Components');
xlabel('Time [s]');
ylabel('s_i');
legend({'s_x', 's_y', 's_z'}, 'Location', 'best');

% -------------------------------------------------
% 4) Control torque components
% -------------------------------------------------
subplot(2,2,4);
hold on; grid on; box on;

for i = 1:3
    plot(t, u(i,:), 'LineWidth', 1.5, 'Color', colors(i,:));
end
ylim([-1.1 1.1]*uMax(1))
title('Control Torque Components');
xlabel('Time [s]');
ylabel('u_i [N \cdot m]');
legend({'u_x', 'u_y', 'u_z'}, 'Location', 'best');

% Optional overall title
sgtitle(['Satellite Attitude Control Results - ', upper(switchType)], ...
        'FontWeight', 'bold');


%% =========================
%  6) Local functions
% =========================
function S = skew3(v)
% Return skew-symmetric matrix of a 3x1 vector
S = [   0   -v(3)  v(2);
      v(3)    0   -v(1);
     -v(2)  v(1)    0 ];
end

function qc = quatConj(q)
% Quaternion conjugate, scalar-first convention
qc = [q(1); -q(2:4)];
end

function q = quatMultiply(q1, q2)
% Quaternion multiplication, scalar-first convention
w1 = q1(1); v1 = q1(2:4);
w2 = q2(1); v2 = q2(2:4);

w = w1*w2 - dot(v1, v2);
v = w1*v2 + w2*v1 + cross(v1, v2);

q = [w; v];
end

function y = satVec(x, phi)
% Component-wise saturation function
y = zeros(size(x));
for i = 1:numel(x)
    if x(i) > phi(i)
        y(i) = 1;
    elseif x(i) < -phi(i)
        y(i) = -1;
    else
        y(i) = x(i) / phi(i);
    end
end
end


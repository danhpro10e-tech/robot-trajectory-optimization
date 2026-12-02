
clc;
clear;
close all;

%% 1. ROBOT PARAMETERS
L1 = 0.15;   % First link length (m)
L2 = 0.12;   % Second link length (m)

%% 2. DRAWING TRAJECTORY
T = 10;              % Drawing time (s)
N = 400;             % Number of samples
t = linspace(0,T,N);

% Circle center and radius
xc = 0.14;
yc = 0.10;
R = 0.04;

phi = 2*pi*t/T;

% Desired Cartesian trajectory
xd = xc + R*cos(phi);
yd = yc + R*sin(phi);

%% 3. INVERSE KINEMATICS
theta1 = zeros(1,N);
theta2 = zeros(1,N);

for i = 1:N
    x = xd(i);
    y = yd(i);

    D = (x^2+y^2-L1^2-L2^2)/(2*L1*L2);

    if abs(D) > 1
        error('Point %d is outside robot workspace.',i);
    end

    % Select one inverse-kinematics branch
    theta2(i) = atan2(sqrt(1-D^2),D);

    theta1(i) = atan2(y,x) ...
        - atan2(L2*sin(theta2(i)), ...
                L1+L2*cos(theta2(i)));
end

%% 4. FORWARD KINEMATICS VERIFICATION
xActual = L1*cos(theta1) ...
        + L2*cos(theta1+theta2);

yActual = L1*sin(theta1) ...
        + L2*sin(theta1+theta2);

positionError = hypot(xActual-xd,yActual-yd);

fprintf('Maximum geometric error = %.3e m\n', ...
        max(positionError));

%% 5. ROBOT ANIMATION
figure('Color','w','Name','2-DOF Drawing Robot');

axis equal;
axis([-0.28 0.28 -0.28 0.28]);
grid on;
hold on;

xlabel('X (m)');
ylabel('Y (m)');
title('Robot Arm Drawing a Circle');

% Desired trajectory
plot(xd,yd,'r--','LineWidth',1.2);

% Robot links
robotLine = plot([0 0 0],[0 0 0], ...
    'b-o','LineWidth',3,'MarkerSize',7);

% Drawn trajectory
drawnLine = plot(nan,nan,'g','LineWidth',2);

legend('Desired trajectory','Robot','Drawn path', ...
       'Location','best');

for i = 1:2:N

    xJoint = L1*cos(theta1(i));
    yJoint = L1*sin(theta1(i));

    xEnd = xActual(i);
    yEnd = yActual(i);

    % Update robot links
    set(robotLine, ...
        'XData',[0 xJoint xEnd], ...
        'YData',[0 yJoint yEnd]);

    % Update drawing trace
    set(drawnLine, ...
        'XData',xActual(1:i), ...
        'YData',yActual(1:i));

    drawnow limitrate;
end

%% 6. JOINT ANGLES
figure('Color','w');

subplot(2,1,1);
plot(t,rad2deg(theta1),'LineWidth',1.5);
ylabel('Theta 1 (deg)');
title('Joint Angles');
grid on;

subplot(2,1,2);
plot(t,rad2deg(theta2),'LineWidth',1.5);
ylabel('Theta 2 (deg)');
xlabel('Time (s)');
grid on;

%% 7. TRAJECTORY COMPARISON
figure('Color','w');

plot(xd,yd,'r--','LineWidth',2);
hold on;
plot(xActual,yActual,'b','LineWidth',1.5);

axis equal;
grid on;

xlabel('X (m)');
ylabel('Y (m)');
title('Desired vs Actual Geometric Trajectory');
legend('Desired','Actual');

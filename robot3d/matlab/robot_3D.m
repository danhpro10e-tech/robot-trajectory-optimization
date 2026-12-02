
clc; clear; close all;

% Create robot
robot = rigidBodyTree('DataFormat','column');

% Link 1
body1 = rigidBody('link1');
joint1 = rigidBodyJoint('joint1','revolute');

setFixedTransform(joint1,eye(4));
joint1.JointAxis = [0 0 1];

body1.Joint = joint1;
addBody(robot,body1,'base');

% Link 2
body2 = rigidBody('link2');
joint2 = rigidBodyJoint('joint2','revolute');

T = trvec2tform([1 0 0]);
setFixedTransform(joint2,T);
joint2.JointAxis = [0 0 1];

body2.Joint = joint2;
addBody(robot,body2,'link1');

% End effector
tool = rigidBody('tool');
fixedJoint = rigidBodyJoint('fixed','fixed');

setFixedTransform(fixedJoint,trvec2tform([0.8 0 0]));
tool.Joint = fixedJoint;

addBody(robot,tool,'link2');

%% Add visual geometry

% Link 1: length 1 m
visual1 = collisionBox(1,0.10,0.10);
T1 = trvec2tform([0.5 0 0]);

addVisual(robot.Bodies{1}, ...
    'Box',[1 0.10 0.10],T1);

% Link 2: length 0.8 m
T2 = trvec2tform([0.4 0 0]);

addVisual(robot.Bodies{2}, ...
    'Box',[0.8 0.08 0.08],T2);



%% STEP 4: Cartesian Straight-Line Trajectory

L1 = 1;
L2 = 0.8;

% Start and target positions
A = [1.0; 0.5];
B = [0.5; 1.2];

% Time
T = 5;
N = 150;
t = linspace(0,T,N);

% Quintic interpolation
tau = t/T;
s = 10*tau.^3 - 15*tau.^4 + 6*tau.^5;

% Cartesian trajectory
P = A + (B-A)*s;

% Joint trajectories
Q = zeros(2,N);

for k = 1:N

    x = P(1,k);
    y = P(2,k);

    c2 = (x^2+y^2-L1^2-L2^2)/(2*L1*L2);

    if abs(c2)>1
        error('Unreachable target');
    end

    theta2 = acos(c2);

    theta1 = atan2(y,x) - ...
        atan2(L2*sin(theta2),L1+L2*cos(theta2));

    Q(:,k) = [theta1;theta2];
end

%% Animation
figure('Color','w');

for k = 1:N

    show(robot,Q(:,k), ...
        'Visuals','on', ...
        'Frames','off', ...
        'PreservePlot',false);

    hold on;

    plot3(P(1,1:k),P(2,1:k), ...
        zeros(1,k),'r-', ...
        'LineWidth',2);

    plot3(B(1),B(2),0,'go', ...
        'MarkerFaceColor','g');

    axis equal;
    axis([-2 2 -2 2 -0.5 0.5]);
    view(3);
    grid on;

    xlabel('X (m)');
    ylabel('Y (m)');
    zlabel('Z (m)');

    title(sprintf('Cartesian Trajectory | t = %.2f s',t(k)));

    drawnow;
end

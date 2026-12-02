
clc;
clear;
close all;

%% 1. THONG SO ROBOT
L1 = 1.0;
L2 = 0.8;

T = 8;
dt = 0.04;
time = 0:dt:T;
N = numel(time);

%% 2. TAO QUY DAO HINH SO 8
xy_des = zeros(N,2);
q_all = zeros(N,2);
xy_actual = zeros(N,2);

for k = 1:N
    s = time(k)/T;

    % Quintic time scaling
    h = 10*s^3 - 15*s^4 + 6*s^5;
    u = 2*pi*h;

    % Quy dao hinh so 8
    x = 1.0 + 0.35*sin(u);
    y = 0.8 + 0.25*sin(2*u);

    xy_des(k,:) = [x y];

    %% 3. DONG HOC NGHICH
    D = (x^2+y^2-L1^2-L2^2)/(2*L1*L2);

    if abs(D) > 1+1e-10
        error('Quy dao vuot ngoai workspace tai t=%.3f', ...
              time(k));
    end

    D = max(-1,min(1,D));

    q2 = atan2(sqrt(max(0,1-D^2)),D);
    q1 = atan2(y,x) - ...
         atan2(L2*sin(q2),L1+L2*cos(q2));

    q_all(k,:) = [q1 q2];

    %% 4. KIEM CHUNG DONG HOC THUAN
    xa = L1*cos(q1)+L2*cos(q1+q2);
    ya = L1*sin(q1)+L2*sin(q1+q2);

    xy_actual(k,:) = [xa ya];
end

err = vecnorm(xy_actual-xy_des,2,2);

fprintf('===== FIGURE-8 TRAJECTORY =====\n');
fprintf('Max IK-FK error: %.12e m\n',max(err));
fprintf('Mean IK-FK error: %.12e m\n',mean(err));

%% 5. XAY DUNG ROBOT
robot = rigidBodyTree('DataFormat','row');

body1 = rigidBody('link1');
joint1 = rigidBodyJoint('joint1','revolute');
joint1.JointAxis = [0 0 1];
setFixedTransform(joint1,eye(4));
body1.Joint = joint1;

visual1 = trvec2tform([L1/2 0 0]) * ...
          axang2tform([0 1 0 pi/2]);
addVisual(body1,'Cylinder',[0.035 L1],visual1);
addBody(robot,body1,'base');

body2 = rigidBody('link2');
joint2 = rigidBodyJoint('joint2','revolute');
joint2.JointAxis = [0 0 1];
setFixedTransform(joint2,trvec2tform([L1 0 0]));
body2.Joint = joint2;

visual2 = trvec2tform([L2/2 0 0]) * ...
          axang2tform([0 1 0 pi/2]);
addVisual(body2,'Cylinder',[0.03 L2],visual2);
addBody(robot,body2,'link1');

%% 6. MO PHONG CHUYEN DONG
fig = figure('Color','w', ...
    'Name','Robot 2DOF - Figure 8');

ax = axes('Parent',fig);

for k = 1:N
    if ~isgraphics(fig)
        break;
    end

    show(robot,q_all(k,:), ...
        'Parent',ax, ...
        'PreservePlot',false, ...
        'Frames','off');

    hold(ax,'on');

    % Quy dao mong muon
    plot(ax,xy_des(:,1),xy_des(:,2),'k--', ...
         'LineWidth',1);

    % Quy dao da di
    plot(ax,xy_actual(1:k,1),xy_actual(1:k,2), ...
         'r-','LineWidth',2);

    % Vi tri dau cong tac
    plot(ax,xy_actual(k,1),xy_actual(k,2), ...
         'ro','MarkerFaceColor','r', ...
         'MarkerSize',6);

    view(ax,2);
    axis(ax,[-0.2 2 -0.2 2]);
    axis(ax,'equal');
    grid(ax,'on');

    xlabel(ax,'X (m)');
    ylabel(ax,'Y (m)');

    title(ax,sprintf( ...
        'Figure-8 Trajectory | t = %.2f s',time(k)));

    hold(ax,'off');
    drawnow;
    pause(dt);
end

%% 7. SO SANH QUY DAO
figure('Color','w','Name','Figure-8 Comparison');

plot(xy_des(:,1),xy_des(:,2),'k--', ...
     'LineWidth',2);
hold on;

plot(xy_actual(:,1),xy_actual(:,2),'r-', ...
     'LineWidth',1.5);

plot(xy_des(1,1),xy_des(1,2),'go', ...
     'MarkerFaceColor','g');

axis equal;
grid on;

xlabel('X (m)');
ylabel('Y (m)');
title('Figure-8: Desired vs FK Reconstructed');
legend('Desired','FK reconstructed','Start/End', ...
       'Location','best');

%% 8. GOC KHOP
figure('Color','w','Name','Figure-8 Joint Angles');

plot(time,rad2deg(q_all(:,1)), ...
     'LineWidth',1.8);
hold on;

plot(time,rad2deg(q_all(:,2)), ...
     'LineWidth',1.8);

grid on;
xlabel('Time (s)');
ylabel('Joint angle (deg)');
legend('Joint 1','Joint 2');
title('Joint Angles - Figure-8');

%% 9. VAN TOC, GIA TOC, JERK
omega = zeros(N,2);
alpha = zeros(N,2);
jerk = zeros(N,2);

for j = 1:2
    omega(:,j) = gradient(q_all(:,j),dt);
    alpha(:,j) = gradient(omega(:,j),dt);
    jerk(:,j) = gradient(alpha(:,j),dt);
end

figure('Color','w','Name','Figure-8 Dynamics');

tiledlayout(3,1);

nexttile;
plot(time,omega,'LineWidth',1.5);
grid on;
ylabel('Velocity (rad/s)');
legend('Joint 1','Joint 2');

nexttile;
plot(time,alpha,'LineWidth',1.5);
grid on;
ylabel('Acceleration (rad/s^2)');

nexttile;
plot(time,jerk,'LineWidth',1.5);
grid on;
ylabel('Jerk (rad/s^3)');
xlabel('Time (s)');

fprintf('Max |velocity| = %.6f rad/s\n', ...
    max(abs(omega),[],'all'));

fprintf('Max |acceleration| = %.6f rad/s^2\n', ...
    max(abs(alpha),[],'all'));

fprintf('Max |jerk| = %.6f rad/s^3\n', ...
    max(abs(jerk),[],'all'));

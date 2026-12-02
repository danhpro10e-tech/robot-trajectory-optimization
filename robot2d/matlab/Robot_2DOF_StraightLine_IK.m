
clc;
clear;
close all;

%% 1. THONG SO ROBOT
L1 = 1.0;
L2 = 0.8;

T = 5;
dt = 0.05;
time = 0:dt:T;
N = numel(time);

% Diem dau va diem cuoi
A = [1.2 0.5];
B = [0.6 1.3];

% Kiem tra doan thang nam trong vung lam viec
rMin = abs(L1-L2);
rMax = L1+L2;

%% 2. TAO QUY DAO THANG TRONG KHONG GIAN XY
xy_des = zeros(N,2);
q_all = zeros(N,2);
xy_actual = zeros(N,2);

for k = 1:N
    t = time(k);
    s = t/T;

    % Quintic time scaling
    h = 10*s^3 - 15*s^4 + 6*s^5;

    % Vi tri mong muon
    x = A(1) + (B(1)-A(1))*h;
    y = A(2) + (B(2)-A(2))*h;

    xy_des(k,:) = [x y];

    % Kiem tra workspace
    r = hypot(x,y);
    if r < rMin-1e-10 || r > rMax+1e-10
        error('Diem quỹ dao nam ngoai workspace');
    end

    %% 3. DONG HOC NGHICH GIAI TICH
    D = (x^2+y^2-L1^2-L2^2)/(2*L1*L2);
    D = max(-1,min(1,D));

    % Chon mot nhanh nghiem
    q2 = atan2(sqrt(max(0,1-D^2)),D);
    q1 = atan2(y,x) - ...
         atan2(L2*sin(q2),L1+L2*cos(q2));

    q_all(k,:) = [q1 q2];

    %% 4. KIEM CHUNG BANG DONG HOC THUAN
    xa = L1*cos(q1)+L2*cos(q1+q2);
    ya = L1*sin(q1)+L2*sin(q1+q2);

    xy_actual(k,:) = [xa ya];
end

% Sai so vi tri
err = vecnorm(xy_actual-xy_des,2,2);

fprintf('===== KET QUA KIEM CHUNG =====\n');
fprintf('Sai so lon nhat: %.12e m\n',max(err));
fprintf('Sai so trung binh: %.12e m\n',mean(err));
fprintf('Goc ban dau: q1=%.2f, q2=%.2f deg\n', ...
    rad2deg(q_all(1,1)),rad2deg(q_all(1,2)));
fprintf('Goc ket thuc: q1=%.2f, q2=%.2f deg\n', ...
    rad2deg(q_all(end,1)),rad2deg(q_all(end,2)));

%% 5. XAY DUNG ROBOT RIGIDBODYTREE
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

%% 6. ANIMATION
fig = figure('Color','w', ...
    'Name','Robot 2DOF - Straight Line IK');

ax = axes('Parent',fig);
axis(ax,[-0.2 2 -0.2 2]);
axis(ax,'equal');
grid(ax,'on');

for k = 1:N
    if ~isgraphics(fig)
        break;
    end

    show(robot,q_all(k,:), ...
        'Parent',ax, ...
        'PreservePlot',false, ...
        'Frames','off');

    hold(ax,'on');

    % Duong thang mong muon
    plot(ax,xy_des(:,1),xy_des(:,2),'k--', ...
        'LineWidth',1.5);

    % Duong da di
    plot(ax,xy_actual(1:k,1),xy_actual(1:k,2), ...
        'r-','LineWidth',2.5);

    % Vi tri hien tai
    plot(ax,xy_actual(k,1),xy_actual(k,2), ...
        'ro','MarkerFaceColor','r');

    % Diem A va B
    plot(ax,A(1),A(2),'go','MarkerFaceColor','g');
    plot(ax,B(1),B(2),'bo','MarkerFaceColor','b');

    view(ax,0,90);
    ax.CameraUpVector = [0 1 0];
    axis(ax,[-0.2 2 -0.2 2]);
    grid(ax,'on');

    xlabel(ax,'X (m)');
    ylabel(ax,'Y (m)');
    title(ax,sprintf('Straight Line IK | t = %.2f s',time(k)));

    hold(ax,'off');
    drawnow;
    pause(dt);
end

%% 7. SO SANH QUY DAO MONG MUON VA THUC TE
figure('Color','w','Name','Trajectory Comparison');

plot(xy_des(:,1),xy_des(:,2),'k--', ...
    'LineWidth',2);
hold on;

plot(xy_actual(:,1),xy_actual(:,2),'r-', ...
    'LineWidth',1.5);

plot(A(1),A(2),'go','MarkerFaceColor','g');
plot(B(1),B(2),'bo','MarkerFaceColor','b');

axis equal;
grid on;
xlabel('X (m)');
ylabel('Y (m)');
title('Desired vs Forward-Kinematics Trajectory');
legend('Desired','FK reconstructed','Start','End', ...
    'Location','best');

%% 8. DO THI GOC KHOP
figure('Color','w','Name','Joint Angles');

plot(time,rad2deg(q_all(:,1)),'LineWidth',1.8);
hold on;
plot(time,rad2deg(q_all(:,2)),'LineWidth',1.8);

grid on;
xlabel('Time (s)');
ylabel('Joint angle (deg)');
legend('q1','q2','Location','best');
title('Joint Angles from Inverse Kinematics');

%% 9. DO THI SAI SO
figure('Color','w','Name','Position Error');

plot(time,err,'LineWidth',1.8);
grid on;
xlabel('Time (s)');
ylabel('Position error (m)');
title('Inverse/Forward Kinematics Consistency Error');

%% 10. PHAN TICH VAN TOC, GIA TOC VA JERK

% Tinh dao ham so cua goc khop
omega = zeros(N,2);
alpha = zeros(N,2);
jerk  = zeros(N,2);

for j = 1:2
    omega(:,j) = gradient(q_all(:,j),dt);
    alpha(:,j) = gradient(omega(:,j),dt);
    jerk(:,j)  = gradient(alpha(:,j),dt);
end

figure('Color','w','Name','Joint Velocity');
plot(time,omega,'LineWidth',1.8);
grid on;
xlabel('Time (s)');
ylabel('Angular velocity (rad/s)');
legend('Joint 1','Joint 2');
title('Joint Angular Velocity');

figure('Color','w','Name','Joint Acceleration');
plot(time,alpha,'LineWidth',1.8);
grid on;
xlabel('Time (s)');
ylabel('Angular acceleration (rad/s^2)');
legend('Joint 1','Joint 2');
title('Joint Angular Acceleration');

figure('Color','w','Name','Joint Jerk');
plot(time,jerk,'LineWidth',1.8);
grid on;
xlabel('Time (s)');
ylabel('Angular jerk (rad/s^3)');
legend('Joint 1','Joint 2');
title('Joint Jerk');

% Thong ke
fprintf('\n===== THONG KE CHUYEN DONG =====\n');

for j = 1:2
    fprintf('\nJoint %d:\n',j);
    fprintf('Max |velocity| = %.6f rad/s\n', ...
        max(abs(omega(:,j))));
    fprintf('Max |acceleration| = %.6f rad/s^2\n', ...
        max(abs(alpha(:,j))));
    fprintf('Max |jerk| = %.6f rad/s^3\n', ...
        max(abs(jerk(:,j))));
end

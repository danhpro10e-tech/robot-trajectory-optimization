
clc;
clear;
close all;

%% =====================================================
% 1. THONG SO ROBOT VA QUY DAO
% =====================================================
L1 = 1.0;
L2 = 0.8;

center = [0.9, 0.8];
R = 0.30;

Tseg = 2.0;         % Thoi gian moi canh (s)
dt = 0.02;
nSeg = 5;
Ttotal = nSeg*Tseg;

% Tao 5 dinh tren duong tron
theta = pi/2 + (0:4)*2*pi/5;
outer = [center(1)+R*cos(theta(:)), ...
         center(2)+R*sin(theta(:))];

% Noi cac dinh cach nhau 2 vi tri
order = [1 3 5 2 4 1];
P = outer(order,:);

%% =====================================================
% 2. TAO QUY DAO CARTESIAN
% =====================================================
nPerSeg = round(Tseg/dt);
N = nSeg*nPerSeg + 1;

time = zeros(N,1);
xy_des = zeros(N,2);
vel_xy = zeros(N,2);
acc_xy = zeros(N,2);
jerk_xy = zeros(N,2);

idx = 0;

for seg = 1:nSeg
    A = P(seg,:);
    B = P(seg+1,:);
    d = B-A;

    % Khong lap lai diem dau cua canh moi
    if seg == 1
        localIndex = 0:nPerSeg;
    else
        localIndex = 1:nPerSeg;
    end

    for m = localIndex
        idx = idx+1;

        tau = m*dt;
        s = tau/Tseg;

        h   = 10*s^3-15*s^4+6*s^5;
        hd  = (30*s^2-60*s^3+30*s^4)/Tseg;
        hdd = (60*s-180*s^2+120*s^3)/Tseg^2;
        hddd = (60-360*s+360*s^2)/Tseg^3;

        time(idx) = (seg-1)*Tseg+tau;

        xy_des(idx,:) = A+d*h;
        vel_xy(idx,:) = d*hd;
        acc_xy(idx,:) = d*hdd;
        jerk_xy(idx,:) = d*hddd;
    end
end

%% =====================================================
% 3. DONG HOC NGHICH VA DAO HAM GIAI TICH
% =====================================================
q_all = zeros(N,2);
omega = zeros(N,2);
alpha = zeros(N,2);
jerk = zeros(N,2);
xy_actual = zeros(N,2);

for k = 1:N
    x = xy_des(k,1);
    y = xy_des(k,2);

    v = vel_xy(k,:)';
    a = acc_xy(k,:)';
    j = jerk_xy(k,:)';

    % Dong hoc nghich
    D = (x^2+y^2-L1^2-L2^2)/(2*L1*L2);

    if abs(D) > 1+1e-10
        error('Quy dao ngoai workspace tai t=%.3f',time(k));
    end

    D = max(-1,min(1,D));

    q2 = atan2(sqrt(max(0,1-D^2)),D);
    q1 = atan2(y,x)- ...
         atan2(L2*sin(q2),L1+L2*cos(q2));

    q = [q1;q2];
    q_all(k,:) = q';

    % Dong hoc thuan
    xy_actual(k,:) = [ ...
        L1*cos(q1)+L2*cos(q1+q2), ...
        L1*sin(q1)+L2*sin(q1+q2)];

    % Jacobian
    s1 = sin(q1);
    c1 = cos(q1);
    s12 = sin(q1+q2);
    c12 = cos(q1+q2);

    J = [-L1*s1-L2*s12, -L2*s12;
          L1*c1+L2*c12,  L2*c12];

    if abs(det(J)) < 1e-8
        error('Robot gan diem ky di tai t=%.3f',time(k));
    end

    % Van toc khop: J*qdot = v
    qd = J\v;

    % Gia toc: J*qdd + Jdot*qd = a
    u = qd(1)+qd(2);

    Jdot = [ ...
        -L1*c1*qd(1)-L2*c12*u, -L2*c12*u;
        -L1*s1*qd(1)-L2*s12*u, -L2*s12*u];

    qdd = J\(a-Jdot*qd);


    % Dao ham bac 2 cua Jacobian
    ud = qdd(1) + qdd(2);

    A = L1*s1*qd(1)^2 - L1*c1*qdd(1) ...
        + L2*s12*u^2 - L2*c12*ud;

    B = L2*s12*u^2 - L2*c12*ud;

    C = -L1*c1*qd(1)^2 - L1*s1*qdd(1) ...
        - L2*c12*u^2 - L2*s12*ud;

    D2 = -L2*c12*u^2 - L2*s12*ud;

    % Tao ma tran 2x2 ro rang
    Jddot = [A B;
        C D2];

    % Kiem tra kich thuoc
    assert(isequal(size(Jddot),[2 2]), ...
        'Jddot must be 2x2');

    % Tinh jerk khop
    qddd = J\(j - 2*Jdot*qdd - Jddot*qd);

    omega(k,:) = qd';
    alpha(k,:) = qdd';
    jerk(k,:)  = qddd';
end

%% =====================================================
% 4. KIEM CHUNG SAI SO
% =====================================================
err = vecnorm(xy_actual-xy_des,2,2);

fprintf('\n===== ROBOT 2DOF - STAR 5 =====\n');
fprintf('Total time: %.2f s\n',Ttotal);
fprintf('Max IK-FK error: %.12e m\n',max(err));

for i = 1:2
    fprintf('\nJoint %d:\n',i);
    fprintf('Max velocity = %.6f rad/s\n', ...
        max(abs(omega(:,i))));
    fprintf('Max acceleration = %.6f rad/s^2\n', ...
        max(abs(alpha(:,i))));
    fprintf('Max jerk = %.6f rad/s^3\n', ...
        max(abs(jerk(:,i))));
end

%% =====================================================
% 5. TAO ROBOT RIGIDBODYTREE
% =====================================================
robot = rigidBodyTree('DataFormat','row');

body1 = rigidBody('link1');
joint1 = rigidBodyJoint('joint1','revolute');
joint1.JointAxis = [0 0 1];
setFixedTransform(joint1,eye(4));
body1.Joint = joint1;

visual1 = trvec2tform([L1/2 0 0])* ...
          axang2tform([0 1 0 pi/2]);
addVisual(body1,'Cylinder',[0.035 L1],visual1);
addBody(robot,body1,'base');

body2 = rigidBody('link2');
joint2 = rigidBodyJoint('joint2','revolute');
joint2.JointAxis = [0 0 1];
setFixedTransform(joint2,trvec2tform([L1 0 0]));
body2.Joint = joint2;

visual2 = trvec2tform([L2/2 0 0])* ...
          axang2tform([0 1 0 pi/2]);
addVisual(body2,'Cylinder',[0.03 L2],visual2);
addBody(robot,body2,'link1');

%% =====================================================
% 6. MO PHONG ROBOT VE NGOI SAO
% =====================================================
fig = figure('Color','w','Name','Robot 2DOF - Star 5');
ax = axes('Parent',fig);

for k = 1:3:N
    if ~isgraphics(fig)
        break;
    end

    show(robot,q_all(k,:), ...
        'Parent',ax, ...
        'PreservePlot',false, ...
        'Frames','off');

    hold(ax,'on');

    % Hinh ngoi sao mong muon
    plot(ax,xy_des(:,1),xy_des(:,2),'k--', ...
        'LineWidth',1);

    % Duong robot da ve
    plot(ax,xy_actual(1:k,1),xy_actual(1:k,2), ...
        'r-','LineWidth',2.5);

    % Danh dau dau cong tac
    plot(ax,xy_actual(k,1),xy_actual(k,2), ...
        'ro','MarkerFaceColor','r', ...
        'MarkerSize',6);

    % Danh dau 5 dinh
    plot(ax,P(:,1),P(:,2),'bo', ...
        'MarkerFaceColor','b', ...
        'MarkerSize',4);

    view(ax,0,90);
    ax.CameraUpVector = [0 1 0];
    axis(ax,[-0.1 1.8 -0.1 1.8]);
    axis(ax,'equal');
    grid(ax,'on');

    xlabel(ax,'X (m)');
    ylabel(ax,'Y (m)');
    title(ax,sprintf('Robot Drawing Star | t = %.2f s',time(k)));

    hold(ax,'off');
    drawnow;
end

%% =====================================================
% 7. SO SANH QUY DAO
% =====================================================
figure('Color','w','Name','Star Trajectory');

plot(xy_des(:,1),xy_des(:,2),'k--','LineWidth',2);
hold on;
plot(xy_actual(:,1),xy_actual(:,2),'r-', ...
    'LineWidth',1.5);

plot(P(:,1),P(:,2),'bo','MarkerFaceColor','b');

axis equal;
grid on;
xlabel('X (m)');
ylabel('Y (m)');
title('Five-point Star: Desired vs FK');
legend('Desired','FK reconstructed','Vertices', ...
    'Location','best');

%% =====================================================
% 8. GOC KHOP
% =====================================================
figure('Color','w','Name','Star Joint Angles');

plot(time,rad2deg(q_all),'LineWidth',1.8);
grid on;
xlabel('Time (s)');
ylabel('Joint angle (deg)');
legend('Joint 1','Joint 2');
title('Joint Angles - Five-point Star');

%% =====================================================
% 9. VAN TOC, GIA TOC, JERK
% =====================================================
figure('Color','w','Name','Star Kinematics');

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

sgtitle('Joint Velocity, Acceleration and Jerk');

%% =====================================================
% 10. KIEM TRA DIEU KIEN TAI CAC DINH
% =====================================================
fprintf('\n===== VERTEX CONDITIONS =====\n');

for seg = 0:nSeg
    k = seg*nPerSeg+1;
    fprintf('t=%5.2f | |omega|=%9.3e | |alpha|=%9.3e\n', ...
        time(k),norm(omega(k,:)),norm(alpha(k,:)));
end

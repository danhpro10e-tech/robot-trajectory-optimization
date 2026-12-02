
clc;
clear;
close all;

%% =====================================================
% 1. THONG SO ROBOT 2DOF
% ======================================================

L1 = 1;          % Chieu dai thanh 1 (m)
L2 = 0.8;        % Chieu dai thanh 2 (m)

T = 5;           % Thoi gian chuyen dong (s)
dt = 0.05;       % Buoc thoi gian (s)

% Goc ban dau va goc ket thuc (rad)
q0 = deg2rad([20 30]);
qf = deg2rad([90 -45]);

%% =====================================================
% 2. XAY DUNG MO HINH ROBOT
% ======================================================

robot = rigidBodyTree('DataFormat','row');

% ----- THANH 1 -----
body1 = rigidBody('link1');

joint1 = rigidBodyJoint('joint1','revolute');
joint1.JointAxis = [0 0 1];

setFixedTransform(joint1,eye(4));
body1.Joint = joint1;

% Hinh hoc thanh 1
Tvisual1 = trvec2tform([L1/2 0 0]) * ...
    axang2tform([0 1 0 pi/2]);

addVisual(body1,'Cylinder',[0.035 L1],Tvisual1);

addBody(robot,body1,'base');

% ----- THANH 2 -----
body2 = rigidBody('link2');

joint2 = rigidBodyJoint('joint2','revolute');
joint2.JointAxis = [0 0 1];

setFixedTransform(joint2,trvec2tform([L1 0 0]));
body2.Joint = joint2;

% Hinh hoc thanh 2
Tvisual2 = trvec2tform([L2/2 0 0]) * ...
    axang2tform([0 1 0 pi/2]);

addVisual(body2,'Cylinder',[0.03 L2],Tvisual2);

addBody(robot,body2,'link1');

%% =====================================================
% 3. TAO QUY DAO QUINTIC
% ======================================================

time = 0:dt:T;
N = length(time);

q_all = zeros(N,2);
x_path = zeros(N,1);
y_path = zeros(N,1);

for k = 1:N

    t = time(k);
    s = t/T;

    % Ham noi suy quintic
    h = 10*s^3 - 15*s^4 + 6*s^5;

    % Goc khop
    q = q0 + (qf-q0)*h;

    q_all(k,:) = q;

    % Dong hoc thuan
    q1 = q(1);
    q2 = q(2);

    x_path(k) = L1*cos(q1) + ...
                L2*cos(q1+q2);

    y_path(k) = L1*sin(q1) + ...
                L2*sin(q1+q2);
end

%% =====================================================
% 4. HIEN THI CHUYEN DONG ROBOT
% ======================================================

figure('Color','w', ...
       'Name','Robot 2DOF Animation');

ax = axes;

for k = 1:N

    q = q_all(k,:);

    % Ve robot
    show(robot,q, ...
        'Parent',ax, ...
        'PreservePlot',false, ...
        'Frames','off');

    hold(ax,'on');

    % Ve quy dao dau cong tac
    plot(ax,x_path(1:k),y_path(1:k), ...
        'r-', ...
        'LineWidth',2);

    % Danh dau vi tri hien tai
    plot(ax,x_path(k),y_path(k), ...
        'ro', ...
        'MarkerFaceColor','r', ...
        'MarkerSize',6);

    % Danh dau diem bat dau
    plot(ax,x_path(1),y_path(1), ...
        'go', ...
        'MarkerFaceColor','g', ...
        'MarkerSize',7);

    % Danh dau diem ket thuc
    plot(ax,x_path(end),y_path(end), ...
        'bo', ...
        'MarkerFaceColor','b', ...
        'MarkerSize',7);

    % Cau hinh truc toa do
    view(ax,2);
    axis(ax,[-2 2 -2 2]);
    axis(ax,'equal');
    grid(ax,'on');

    xlabel(ax,'X (m)');
    ylabel(ax,'Y (m)');

    title(ax,sprintf( ...
        'Time = %.2f s | q1 = %.1f deg | q2 = %.1f deg', ...
        time(k), ...
        rad2deg(q(1)), ...
        rad2deg(q(2))));

    hold(ax,'off');

    drawnow;
    pause(dt);
end

%% =====================================================
% 5. VE TOAN BO QUY DAO DAU CONG TAC
% ======================================================

figure('Color','w', ...
       'Name','End Effector Trajectory');

plot(x_path,y_path,'r-', ...
    'LineWidth',2);

hold on;

plot(x_path(1),y_path(1),'go', ...
    'MarkerFaceColor','g', ...
    'MarkerSize',8);

plot(x_path(end),y_path(end),'bo', ...
    'MarkerFaceColor','b', ...
    'MarkerSize',8);

grid on;
axis equal;

xlabel('X (m)');
ylabel('Y (m)');

title('Quy dao dau cong tac Robot 2DOF');

legend('Quy dao', ...
       'Diem bat dau', ...
       'Diem ket thuc', ...
       'Location','best');

%% =====================================================
% 6. HIEN THI KET QUA
% ======================================================

fprintf('\n===== KET QUA ROBOT 2DOF =====\n');

fprintf('Thoi gian: %.2f s\n',T);

fprintf('Goc khop 1: %.1f -> %.1f deg\n', ...
    rad2deg(q0(1)),rad2deg(qf(1)));

fprintf('Goc khop 2: %.1f -> %.1f deg\n', ...
    rad2deg(q0(2)),rad2deg(qf(2)));

fprintf('\nToa do ban dau:\n');
fprintf('X = %.4f m\n',x_path(1));
fprintf('Y = %.4f m\n',y_path(1));

fprintf('\nToa do ket thuc:\n');
fprintf('X = %.4f m\n',x_path(end));
fprintf('Y = %.4f m\n',y_path(end));

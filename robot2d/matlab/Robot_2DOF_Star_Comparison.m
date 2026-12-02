
clc; clear; close all;

%% =====================================================
% 1. THONG SO
% =====================================================
L1 = 1.0;
L2 = 0.8;

T = 10;
dt = 0.01;
t = (0:dt:T)';
N = numel(t);

center = [0.9 0.8];
R = 0.30;

nSeg = 5;
Tseg = T/nSeg;

%% =====================================================
% 2. TAO 5 DINH NGOI SAO
% =====================================================
theta = pi/2 + (0:4)'*2*pi/5;

outer = [center(1)+R*cos(theta), ...
         center(2)+R*sin(theta)];

order = [1 3 5 2 4 1];
P = outer(order,:);

%% =====================================================
% 3. PHUONG PHAP 1: QUINTIC TUNG CANH
% =====================================================
xy1 = zeros(N,2);

for k = 1:N
    seg = min(floor(t(k)/Tseg)+1,nSeg);
    tau = t(k)-(seg-1)*Tseg;
    s = max(0,min(1,tau/Tseg));

    h = 10*s^3-15*s^4+6*s^5;

    xy1(k,:) = P(seg,:) + ...
        (P(seg+1,:)-P(seg,:))*h;
end

%% =====================================================
% 4. PHUONG PHAP 2: B-SPLINE LAM TRON
% =====================================================
% Tao cac diem dieu khien gan cac dinh.
% Moi dinh duoc thay bang 2 diem tren 2 canh ke.
% Tham so beta cang lon thi goc cang tron.

beta = 0.18;

C = zeros(10,2);
for i = 1:5
    prev = P(mod(i-2,5)+1,:);
    curr = P(i,:);
    next = P(mod(i,5)+1,:);

    C(2*i-1,:) = (1-beta)*curr + beta*prev;
    C(2*i,:)   = (1-beta)*curr + beta*next;
end

% B-spline tuan hoan bang de Boor
degree = 5;
Cperiod = [C; C(1:degree,:)];

nCtrl = size(Cperiod,1);
knots = 0:(nCtrl+degree);

xy2 = zeros(N,2);

for k = 1:N
    u = degree + (t(k)/T)*(size(C,1));

    if k == N
        u = u-1e-10;
    end

    xy2(k,:) = deBoorPoint( ...
        u,degree,knots,Cperiod);
end

%% =====================================================
% 5. DONG HOC NGHICH
% =====================================================
q1 = zeros(N,2);
q2 = zeros(N,2);

for k = 1:N
    q1(k,:) = IK2R(xy1(k,:),L1,L2);
    q2(k,:) = IK2R(xy2(k,:),L1,L2);
end

%% =====================================================
% 6. DAO HAM SO
% =====================================================
[v1,a1,j1] = jointDerivatives(q1,dt);
[v2,a2,j2] = jointDerivatives(q2,dt);

% Loai bo mau gan bien de giam sai so sai phan
valid = 4:N-3;

%% =====================================================
% 7. THONG KE
% =====================================================
fprintf('\n========== QUINTIC ==========\n');
printStats(v1,a1,j1,valid);

fprintf('\n========== B-SPLINE ==========\n');
printStats(v2,a2,j2,valid);

% Sai lech hinh hoc giua hai duong theo cung moc thoi gian
pointwiseError = vecnorm(xy2-xy1,2,2);

fprintf('\nMax time-aligned deviation = %.6f m\n', ...
    max(pointwiseError));

% Sai lech gan nhat den duong ngoi sao
geoError = zeros(N,1);
for k = 1:N
    dmin = inf;
    for s = 1:nSeg
        A = P(s,:);
        B = P(s+1,:);
        AB = B-A;
        lambda = dot(xy2(k,:)-A,AB)/dot(AB,AB);
        lambda = max(0,min(1,lambda));
        Q = A+lambda*AB;
        dmin = min(dmin,norm(xy2(k,:)-Q));
    end
    geoError(k) = dmin;
end

fprintf('Max geometric deviation = %.6f m\n', ...
    max(geoError));

%% =====================================================
% 8. VE SO SANH QUY DAO
% =====================================================
figure('Color','w','Name','Trajectory Comparison');

plot(xy1(:,1),xy1(:,2),'b-', ...
    'LineWidth',2);
hold on;
plot(xy2(:,1),xy2(:,2),'r-', ...
    'LineWidth',2);

plot(P(:,1),P(:,2),'ko', ...
    'MarkerFaceColor','k');

axis equal; grid on;
xlabel('X (m)');
ylabel('Y (m)');
legend('Quintic','B-spline','Vertices', ...
    'Location','best');
title('Five-point Star Trajectory Comparison');

%% =====================================================
% 9. SO SANH GOC KHOP
% =====================================================
figure('Color','w','Name','Joint Angles');
tiledlayout(2,1);

nexttile;
plot(t,rad2deg(q1(:,1)),'b-', ...
     t,rad2deg(q2(:,1)),'r--','LineWidth',1.5);
grid on;
ylabel('q1 (deg)');
legend('Quintic','B-spline');

nexttile;
plot(t,rad2deg(q1(:,2)),'b-', ...
     t,rad2deg(q2(:,2)),'r--','LineWidth',1.5);
grid on;
ylabel('q2 (deg)');
xlabel('Time (s)');

%% =====================================================
% 10. SO SANH VAN TOC, GIA TOC, JERK
% =====================================================
figure('Color','w','Name','Motion Comparison');
tiledlayout(3,2);

nexttile;
plot(t,v1(:,1),'b',t,v2(:,1),'r--');
grid on; title('Joint 1 Velocity');

nexttile;
plot(t,v1(:,2),'b',t,v2(:,2),'r--');
grid on; title('Joint 2 Velocity');

nexttile;
plot(t,a1(:,1),'b',t,a2(:,1),'r--');
grid on; title('Joint 1 Acceleration');

nexttile;
plot(t,a1(:,2),'b',t,a2(:,2),'r--');
grid on; title('Joint 2 Acceleration');

nexttile;
plot(t,j1(:,1),'b',t,j2(:,1),'r--');
grid on; title('Joint 1 Jerk');

nexttile;
plot(t,j1(:,2),'b',t,j2(:,2),'r--');
grid on; title('Joint 2 Jerk');

sgtitle('Quintic vs B-spline');

%% =====================================================
% 11. BIEU DO JERK CUC DAI
% =====================================================
maxJ1 = max(abs(j1(valid,:)),[],'all');
maxJ2 = max(abs(j2(valid,:)),[],'all');

figure('Color','w','Name','Maximum Jerk');
bar([maxJ1 maxJ2]);
set(gca,'XTickLabel',{'Quintic','B-spline'});
ylabel('Max absolute jerk (rad/s^3)');
title('Maximum Joint Jerk');
grid on;

%% =====================================================
% LOCAL FUNCTIONS
% =====================================================

function q = IK2R(p,L1,L2)
    x = p(1);
    y = p(2);

    D = (x^2+y^2-L1^2-L2^2)/(2*L1*L2);

    if abs(D)>1+1e-9
        error('Point outside workspace');
    end

    D = max(-1,min(1,D));

    q2 = atan2(sqrt(max(0,1-D^2)),D);
    q1 = atan2(y,x)- ...
         atan2(L2*sin(q2),L1+L2*cos(q2));

    q = [q1 q2];
end

function [v,a,j] = jointDerivatives(q,dt)
    v = zeros(size(q));
    a = zeros(size(q));
    j = zeros(size(q));

    for i = 1:size(q,2)
        v(:,i) = gradient(q(:,i),dt);
        a(:,i) = gradient(v(:,i),dt);
        j(:,i) = gradient(a(:,i),dt);
    end
end

function printStats(v,a,j,valid)
    for i = 1:2
        fprintf('Joint %d:\n',i);
        fprintf('  Max velocity = %.6f rad/s\n', ...
            max(abs(v(valid,i))));
        fprintf('  Max acceleration = %.6f rad/s^2\n', ...
            max(abs(a(valid,i))));
        fprintf('  Max jerk = %.6f rad/s^3\n', ...
            max(abs(j(valid,i))));
    end
end

function point = deBoorPoint(u,p,U,C)
    n = size(C,1);
    k = find(U<=u,1,'last');

    k = max(p+1,min(k,n));

    d = C(k-p:k,:);

    for r = 1:p
        for j = p:-1:r
            i = k-p+j;
            denom = U(i+p-r+1)-U(i);
            if denom == 0
                alpha = 0;
            else
                alpha = (u-U(i))/denom;
            end

            d(j+1,:) = (1-alpha)*d(j,:) + ...
                        alpha*d(j+1,:);
        end
    end

    point = d(p+1,:);
end

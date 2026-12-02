clear; clc; close all;

% Hình lập phương cạnh 0.2 m
a = 0.20;

% Tọa độ góc đặt hình trong không gian
origin = [0.60, 0.00, 0.20];

% 8 đỉnh: mỗi hàng là [x, y, z]
V = origin + a * [
    0 0 0
    1 0 0
    1 1 0
    0 1 0
    0 0 1
    1 0 1
    1 1 1
    0 1 1
    ];

% 12 cạnh: mỗi hàng chứa chỉ số hai đỉnh
E = [
    1 2; 2 3; 3 4; 4 1
    5 6; 6 7; 7 8; 8 5
    1 5; 2 6; 3 7; 4 8
    ];

figure('Color','w');
hold on; grid on; axis equal;
xlabel('x [m]');
ylabel('y [m]');
zlabel('z [m]');
title('Hinh lap phuong 3D - khung day');
view(40,25);

% Hiển thị các đỉnh
plot3(V(:,1), V(:,2), V(:,3), ...
    'ko', 'MarkerFaceColor','k');

for k = 1:size(V,1)
    text(V(k,1), V(k,2), V(k,3), ...
        sprintf('  P%d',k));
end

% Vẽ lần lượt từng cạnh
for k = 1:size(E,1)
    p0 = V(E(k,1),:);
    p1 = V(E(k,2),:);

    % Nội suy điểm trên cạnh
    s = linspace(0,1,101)';
    path = (1-s)*p0 + s*p1;

    plot3(path(:,1), path(:,2), path(:,3), ...
        'b-', 'LineWidth',2);

    drawnow;
    pause(0.15);
end

rotate3d on;

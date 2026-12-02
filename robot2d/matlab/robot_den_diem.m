clear;
clc;
close all;

% 1. Chiều dài hai thanh (cm)
L1 = 10;
L2 = 7;

% 2. Điểm muốn đưa đầu cánh tay đến
xD = 5;
yD = 6;

% 3. Kiểm tra khả năng với tới
r = hypot(xD, yD);

if r > L1 + L2 || r < abs(L1 - L2)
    error('Điểm đích nằm ngoài vùng với tới của robot.');
end

% 4. Động học nghịch: tính góc đích
c2 = (xD^2 + yD^2 - L1^2 - L2^2) / (2*L1*L2);

% Tránh sai số số học làm c2 vượt ngoài [-1, 1]
c2 = max(-1, min(1, c2));

theta2D = acosd(c2);

theta1D = atan2d(yD, xD) ...
    - atan2d(L2*sind(theta2D), L1 + L2*cosd(theta2D));

fprintf('Góc khớp gốc cần đến: %.2f độ\n', theta1D);
fprintf('Góc khớp khuỷu cần đến: %.2f độ\n', theta2D);

% 5. Tư thế ban đầu
theta1Start = 30;
theta2Start = 0;

% Tạo các góc trung gian để chuyển động
goc1 = linspace(theta1Start, theta1D, 61);
goc2 = linspace(theta2Start, theta2D, 61);

% 6. Chuẩn bị hình vẽ
figure;
hold on;
grid on;
axis equal;
xlim([-20 20]);
ylim([-20 20]);
xlabel('x (cm)');
ylabel('y (cm)');

hD = plot(xD, yD, 'kx', ...
    'MarkerSize', 13, 'LineWidth', 2);

h1 = plot(nan, nan, 'b-o', ...
    'LineWidth', 5, 'MarkerSize', 8);

h2 = plot(nan, nan, 'r-o', ...
    'LineWidth', 5, 'MarkerSize', 8);

legend([h1 h2 hD], {'Thanh 1', 'Thanh 2', 'Điểm đích'}, ...
    'Location', 'northwest');

% 7. Cho robot chuyển động đến điểm đích
for k = 1:length(goc1)

    theta1 = goc1(k);
    theta2 = goc2(k);

    % Động học thuận: tính vị trí từ góc
    xA = L1*cosd(theta1);
    yA = L1*sind(theta1);

    xP = xA + L2*cosd(theta1 + theta2);
    yP = yA + L2*sind(theta1 + theta2);

    set(h1, 'XData', [0 xA], 'YData', [0 yA]);
    set(h2, 'XData', [xA xP], 'YData', [yA yP]);

    title(sprintf('Đưa đầu cánh tay đến (%.1f; %.1f) cm', xD, yD));

    drawnow;
    pause(0.05);
end

% 8. Kiểm tra vị trí cuối
saiSo = hypot(xP - xD, yP - yD);

fprintf('Vị trí cuối: (%.4f; %.4f) cm\n', xP, yP);
fprintf('Sai số vị trí: %.8f cm\n', saiSo);

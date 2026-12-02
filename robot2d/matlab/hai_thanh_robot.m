clear;
clc;
close all;

% Chiều dài hai thanh (cm)
L1 = 10;
L2 = 7;

% Góc hai khớp (độ)
theta1 = 30;   % Thanh 1 so với phương ngang
theta2 = 0;   % Thanh 2 so với hướng thanh 1

% Tọa độ khớp khuỷu A
xA = L1 * cosd(theta1);
yA = L1 * sind(theta1);

% Tọa độ đầu cánh tay P
xP = xA + L2 * cosd(theta1 + theta2);
yP = yA + L2 * sind(theta1 + theta2);

% Vẽ thanh 1: từ O đến A
figure;
h1 = plot([0 xA], [0 yA], 'b-o', ...
    'LineWidth', 5, 'MarkerSize', 9);
hold on;

% Vẽ thanh 2: từ A đến P
h2 = plot([xA xP], [yA yP], 'r-o', ...
    'LineWidth', 5, 'MarkerSize', 9);

% Ghi tên các điểm
text(0, -1.5, 'O: Khớp gốc');
text(xA + 0.5, yA, 'A: Khớp khuỷu');
text(xP + 0.5, yP, 'P: Đầu cánh tay');

% Thiết lập khung hình
grid on;
axis equal;
xlim([-20 20]);
ylim([-20 20]);
xlabel('x (cm)');
ylabel('y (cm)');
title('Cánh tay robot hai thanh');
legend([h1 h2], {'Thanh 1', 'Thanh 2'}, ...
    'Location', 'northwest');

% In tọa độ
fprintf('Khớp A: x = %.2f, y = %.2f cm\n', xA, yA);
fprintf('Đầu P:  x = %.2f, y = %.2f cm\n', xP, yP);
% Xóa nhãn chữ cũ
delete(findall(gca, 'Type', 'text'));

% Tạo 61 giá trị góc cho mỗi khớp
goc1 = linspace(30, 70, 61);
goc2 = linspace(0, 60, 61);

for k = 1:length(goc1)

    % Góc hai khớp tại bước k
    theta1 = goc1(k);
    theta2 = goc2(k);

    % Tính lại vị trí khớp khuỷu A
    xA = L1 * cosd(theta1);
    yA = L1 * sind(theta1);

    % Tính lại vị trí đầu cánh tay P
    xP = xA + L2 * cosd(theta1 + theta2);
    yP = yA + L2 * sind(theta1 + theta2);

    % Cập nhật thanh 1
    set(h1, 'XData', [0 xA], ...
        'YData', [0 yA]);

    % Cập nhật thanh 2
    set(h2, 'XData', [xA xP], ...
        'YData', [yA yP]);

    title(sprintf('Khớp gốc: %.1f° | Khớp khuỷu: %.1f°', ...
        theta1, theta2));

    drawnow;
    pause(0.05);
end

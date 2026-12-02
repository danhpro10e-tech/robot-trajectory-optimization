
clc;
clear;
close all;

% STEP 4: BRANCH SEARCH FOR MINIMUM JERK
% Educational implementation.
% NOT a certified interval branch-and-bound solver.

q = [0 30 60 90];
T = 4;
hmin = 0.1;

% Maximum subdivision depth
maxDepth = 9;

% Initial box: [h1_min h1_max h2_min h2_max]
boxes = [hmin, T-2*hmin, hmin, T-2*hmin, 0];

% Initial feasible solution
hBest = [T/3 T/3 T/3];
JBest = jerkObjective(hBest,q);

history = [];
evaluations = 0;
processed = 0;

while ~isempty(boxes)

    % Take the first box
    B = boxes(1,:);
    boxes(1,:) = [];
    processed = processed+1;

    xL = B(1);
    xU = B(2);
    yL = B(3);
    yU = B(4);
    depth = B(5);

    % Entire box is infeasible
    if xL+yL > T-hmin
        continue;
    end

    % Evaluate a feasible candidate
    % Use midpoint of the box, projected if necessary
    x = (xL+xU)/2;
    y = (yL+yU)/2;

    if x+y > T-hmin
        excess = x+y-(T-hmin);
        x = x-excess/2;
        y = y-excess/2;
    end

    if x >= hmin && y >= hmin && ...
       x <= xU && y <= yU && ...
       x+y <= T-hmin

        h = [x y T-x-y];
        J = jerkObjective(h,q);
        evaluations = evaluations+1;

        if J < JBest
            JBest = J;
            hBest = h;
        end
    end

    history(end+1,:) = [processed JBest];

    % Stop subdividing at the selected depth
    if depth >= maxDepth
        continue;
    end

    % Branch: bisect the longest side
    if (xU-xL) >= (yU-yL)
        mid = (xL+xU)/2;

        B1 = [xL mid yL yU depth+1];
        B2 = [mid xU yL yU depth+1];
    else
        mid = (yL+yU)/2;

        B1 = [xL xU yL mid depth+1];
        B2 = [xL xU mid yU depth+1];
    end

    % Append child boxes
    boxes = [boxes; B1; B2];

end

fprintf('\n--- BRANCH SEARCH RESULT ---\n');
fprintf('Best h1 = %.6f s\n',hBest(1));
fprintf('Best h2 = %.6f s\n',hBest(2));
fprintf('Best h3 = %.6f s\n',hBest(3));
fprintf('Best sampled jerk = %.6f deg/s^3\n',JBest);
fprintf('Function evaluations = %d\n',evaluations);
fprintf('Processed boxes = %d\n',processed);

figure('Color','w');
plot(history(:,1),history(:,2),'LineWidth',1.8);
xlabel('Processed boxes');
ylabel('Best jerk found (deg/s^3)');
title('Branch Search Convergence');
grid on;

% -------------------------------------------------
% Minimum jerk objective for three cubic segments
% -------------------------------------------------
function J = jerkObjective(h,q)

    n = length(h);

    v = zeros(1,n+1);
    A = zeros(n-1);
    b = zeros(n-1,1);

    for i = 1:n-1
        A(i,i) = 4/h(i)+4/h(i+1);

        if i > 1
            A(i,i-1) = 2/h(i);
        end

        if i < n-1
            A(i,i+1) = 2/h(i+1);
        end

        b(i) = 6*((q(i+1)-q(i))/h(i)^2 + ...
                  (q(i+2)-q(i+1))/h(i+1)^2);
    end

    v(2:n) = (A\b)';

    j = zeros(1,n);

    for i = 1:n
        dq = q(i+1)-q(i);

        j(i) = 6*(v(i)+v(i+1))/h(i)^2 ...
               -12*dq/h(i)^3;
    end

    J = max(abs(j));
end

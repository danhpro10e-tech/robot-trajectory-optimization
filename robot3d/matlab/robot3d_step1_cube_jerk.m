%% 3R spatial arm: cube edges, analytical IK and minimax reference jerk
% Run the entire script. Base MATLAB only; no input file needed.
% KINEMATIC verification, not closed-loop tracking or a contact process.
clear; clc; close all;
robot.L1=0.60; robot.L2=0.50; robot.z0=0.15;
cubeSide=0.20; origin=[0.60 0.00 0.20];
T=32; N=1001; Ncheck=2001; hmin=0.25;
vMax=[1.5 1.5 1.5]; aMax=[4 4 4]; % Illustrative limits
animateRobot=true; frameStride=25; framePause=0.01;
V=origin+cubeSide*[0 0 0;1 0 0;1 1 0;0 1 0; ...
    0 0 1;1 0 1;1 1 1;0 1 1];
E=[1 2;2 3;3 4;4 1;5 6;6 7;7 8;8 5;1 5;2 6;3 7;4 8];
% Continuous closed route: 12 unique edges plus 4 repeated vertical edges.
% All cube vertices have odd degree; a once-only continuous traversal is impossible.
route=[1 2 3 4 1 5 6 2 6 7 3 7 8 4 8 5 1];
P=V(route,:); m=size(P,1)-1;
assert(size(unique(sort([route(1:end-1)' route(2:end)'],2),'rows'),1)==12);
C=zeros(m,1); Ccheck=C; ell=C; sigmaMin=C;
for i=1:m
    A=segment(P(i,:),P(i+1,:),N,robot);
    B=segment(P(i,:),P(i+1,:),Ncheck,robot);
    C(i)=max(abs(A.jerk),[],'all');
    Ccheck(i)=max(abs(B.jerk),[],'all');
    ell(i)=max([hmin, max(max(abs(B.qd),[],1)./vMax), ...
        max(sqrt(max(abs(B.qdd),[],1)./aMax))]);
    sigmaMin(i)=min(B.sigma);
end
% Use the denser verification grid for the reported timing coefficients.
Cused=max(C,Ccheck);
assert(T>=sum(ell),'Total time is below the sampled feasibility bound.');
H=[repmat(T/m,m,1),allocate(Cused,ell,T)];
methodNames={'Equal_time','Minimax_jerk'};
R=cell(2,1); cells=cell(2,1);
for k=1:2
    R{k}=trajectory(P,H(:,k),Ncheck,robot);
    r=R{k}; res=sqrt(sum((r.fk-r.p).^2,2));
    item.method=methodNames{k}; item.total_time_s=sum(H(:,k));
    item.peak_reference_jerk_rad_s3=max(abs(r.jerk),[],'all');
    item.peak_velocity_rad_s=max(abs(r.qd),[],'all');
    item.peak_acceleration_rad_s2=max(abs(r.qdd),[],'all');
    item.max_ik_fk_residual_m=max(res);
    item.rms_ik_fk_residual_m=sqrt(mean(res.^2));
    item.min_sigma_J_m_per_rad=min(r.sigma);
    item.sampled_velocity_pass=all(max(abs(r.qd),[],1)<=vMax+1e-9);
    item.sampled_acceleration_pass=all(max(abs(r.qdd),[],1)<=aMax+1e-9);
    cells{k}=item;
end
comparison=struct2table(vertcat(cells{:}));
reduction=100*(1-comparison.peak_reference_jerk_rad_s3(2)/ ...
    comparison.peak_reference_jerk_rad_s3(1));
baseDir=fileparts(mfilename('fullpath')); if isempty(baseDir),baseDir=pwd;end
outDir=fullfile(baseDir,['cube3d_' datestr(now,'yyyymmdd_HHMMSS')]);
if exist(outDir,'dir'),outDir=tempname(baseDir);end
mkdir(outDir);
writetable(comparison,fullfile(outDir,'comparison_cube3d.csv'));
allocation=table((1:m)',route(1:end-1)',route(2:end)',Cused,ell,H(:,1),H(:,2), ...
    'VariableNames',{'segment','from_vertex','to_vertex','C_sampled', ...
    'lower_time_s','equal_time_s','minimax_time_s'});
writetable(allocation,fullfile(outDir,'allocation_cube3d.csv'));
save(fullfile(outDir,'cube3d_data.mat'),'robot','V','E','P','route','T', ...
    'H','C','Ccheck','Cused','ell','R','comparison','vMax','aMax');
fid=fopen(fullfile(outDir,'summary_cube3d.txt'),'w'); assert(fid>=0);
for stream=[1 fid]
    fprintf(stream,'3R SPATIAL ARM: CUBE, KINEMATICS ONLY\n');
    fprintf(stream,'L1=%.3g m; L2=%.3g m; base height=%.3g m\n', ...
        robot.L1,robot.L2,robot.z0);
    fprintf(stream,'Cube side=%.3g m; total time=%.3g s; segments=%d\n',cubeSide,T,m);
    fprintf(stream,'12 unique edges, four vertical edges repeated; continuous closed route.\n');
    fprintf(stream,'Fixed IK branch q3<=0; position only; tool orientation unconstrained.\n');
    fprintf(stream,'Grid sizes=%d,%d; max relative coefficient change=%.9g\n', ...
        N,Ncheck,max(abs(Ccheck-C)./max(Ccheck,eps)));
    fprintf(stream,'Minimax peak reference jerk reduction vs equal=%.6g percent\n',reduction);
    for k=1:2
        fprintf(stream,'%s: peak jerk=%.9g rad/s^3; IK-FK max=%.9g m; min sigma=%.9g m/rad\n', ...
            methodNames{k},comparison.peak_reference_jerk_rad_s3(k), ...
            comparison.max_ik_fk_residual_m(k),comparison.min_sigma_J_m_per_rad(k));
        fprintf(stream,'  Sampled velocity/acceleration pass=%d/%d\n', ...
            comparison.sampled_velocity_pass(k),comparison.sampled_acceleration_pass(k));
    end
    fprintf(stream,'Analytical derivatives within segments; jerk is one-sided at junctions.\n');
    fprintf(stream,'Repeated timestamps preserve both jerk limits at a junction.\n');
    fprintf(stream,'Grid checks are numerical evidence, not certified continuous extrema.\n');
    fprintf(stream,'No dynamics, controller, sensor noise, contact or collision checking.\n');
    fprintf(stream,'IK-FK residual is numerical consistency, not physical tracking accuracy.\n');
end
fclose(fid); disp(comparison); fprintf('Results saved in: %s\n',outDir);
f1=figure('Color','w'); hold on; grid on; axis equal; view(40,25);
for e=1:size(E,1)
    plot3(V(E(e,:),1),V(E(e,:),2),V(E(e,:),3),'k--','LineWidth',1);
end
r=R{2}; plot3(r.fk(:,1),r.fk(:,2),r.fk(:,3),'r-','LineWidth',1.5);
plot3(V(:,1),V(:,2),V(:,3),'ko');
xlabel('x [m]');ylabel('y [m]');zlabel('z [m]');
title('3D cube: desired edges and FK reconstruction');
exportgraphics(f1,fullfile(outDir,'path_cube3d.png'),'Resolution',180);
f2=figure('Color','w');
for k=1:2
    subplot(2,1,k);plot(R{k}.t,R{k}.jerk,'LineWidth',1);
    grid on;xlabel('t [s]');ylabel('One-sided jerk [rad/s^3]');
    title(strrep(methodNames{k},'_',' '));legend('Joint 1','Joint 2','Joint 3');
end
exportgraphics(f2,fullfile(outDir,'jerk_cube3d.png'),'Resolution',180);
if animateRobot
    figure('Color','w');hold on;grid on;axis equal;view(40,25);
    xlabel('x [m]');ylabel('y [m]');zlabel('z [m]');
    xlim([-0.15 1.15]);ylim([-0.65 0.65]);zlim([0 1.15]);
    for e=1:size(E,1)
        plot3(V(E(e,:),1),V(E(e,:),2),V(E(e,:),3),'k:');
    end
    arm=plot3(nan,nan,nan,'o-','LineWidth',4,'MarkerSize',6);
    trail=animatedline('Color',[0.85 0.15 0.1],'LineWidth',1.5);
    frames=unique([1:frameStride:numel(r.t),numel(r.t)]);
    for k=frames
        if ~isgraphics(arm),break;end
        Q=jointPoints(r.q(k,:),robot);
        set(arm,'XData',Q(:,1),'YData',Q(:,2),'ZData',Q(:,3));
        % Add every Cartesian point between displayed frames, preserving corners.
        if k==frames(1),prev=1;end
        addpoints(trail,r.fk(prev:k,1),r.fk(prev:k,2),r.fk(prev:k,3));prev=k+1;
        title(sprintf('Kinematic animation, minimax: t = %.2f s',r.t(k)));
        drawnow;pause(framePause);
    end
end

function S=segment(p0,p1,N,b)
    u=linspace(0,1,N)';d=p1-p0;
    s=10*u.^3-15*u.^4+6*u.^5;
    sd=30*u.^2-60*u.^3+30*u.^4;
    sdd=60*u-180*u.^2+120*u.^3;
    sj=60-360*u+360*u.^2;
    S.u=u;S.p=p0+s*d;S.q=zeros(N,3);S.qd=S.q;S.qdd=S.q;S.jerk=S.q;
    S.fk=S.q;S.sigma=zeros(N,1);
    for n=1:N
        p=S.p(n,:)';rho=hypot(p(1),p(2));z=p(3)-b.z0;
        D=(rho^2+z^2-b.L1^2-b.L2^2)/(2*b.L1*b.L2);
        assert(rho>1e-9 && abs(D)<1-1e-9,'Unreachable point or singular IK branch.');
        q3=atan2(-sqrt(1-D^2),D);
        q2=atan2(z,rho)-atan2(b.L2*sin(q3),b.L1+b.L2*cos(q3));
        q=[atan2(p(2),p(1));q2;q3];
        [fk,J]=kinematics(q,b);
        v=J\(sd(n)*d');
        acc=J\(sdd(n)*d'-hessian(q,v,v,b));
        jerk=J\(sj(n)*d'-3*hessian(q,v,acc,b)-third(q,v,b));
        S.q(n,:)=q';S.qd(n,:)=v';S.qdd(n,:)=acc';S.jerk(n,:)=jerk';
        S.fk(n,:)=fk';sv=svd(J);S.sigma(n)=min(sv);
    end
end

function [p,J]=kinematics(q,b)
    er=[cos(q(1));sin(q(1));0];et=[-sin(q(1));cos(q(1));0];ez=[0;0;1];
    phi=[q(2);q(2)+q(3)];l=[b.L1;b.L2];
    r=sum(l.*cos(phi));z=sum(l.*sin(phi));
    p=r*er+(b.z0+z)*ez;
    J=[r*et, -z*er+r*ez, -b.L2*sin(phi(2))*er+b.L2*cos(phi(2))*ez];
end

function out=hessian(q,v,w,b)
    er=[cos(q(1));sin(q(1));0];et=[-sin(q(1));cos(q(1));0];
    phi=[q(2);q(2)+q(3)];l=[b.L1;b.L2];
    bv=[v(2);v(2)+v(3)];bw=[w(2);w(2)+w(3)];
    r=sum(l.*cos(phi));rv=-sum(l.*sin(phi).*bv);rw=-sum(l.*sin(phi).*bw);
    rvw=-sum(l.*cos(phi).*bv.*bw);zvw=-sum(l.*sin(phi).*bv.*bw);
    out=(rvw-r*v(1)*w(1))*er+(rv*w(1)+rw*v(1))*et+[0;0;zvw];
end

function out=third(q,v,b)
    er=[cos(q(1));sin(q(1));0];et=[-sin(q(1));cos(q(1));0];
    phi=[q(2);q(2)+q(3)];l=[b.L1;b.L2];beta=[v(2);v(2)+v(3)];
    r=sum(l.*cos(phi));r1=-sum(l.*sin(phi).*beta);
    r2=-sum(l.*cos(phi).*beta.^2);r3=sum(l.*sin(phi).*beta.^3);
    z3=-sum(l.*cos(phi).*beta.^3);alpha=v(1);
    out=(r3-3*r1*alpha^2)*er+(3*r2*alpha-r*alpha^3)*et+[0;0;z3];
end

function h=allocate(C,ell,T)
    % Epigraph feasibility: sum(max(ell,(C/z)^(1/3))) <= T.
    lo=0;hi=max(C./ell.^3);
    for k=1:100
        z=(lo+hi)/2;
        if sum(max(ell,(C/z).^(1/3)))>T,lo=z;else,hi=z;end
    end
    h=max(ell,(C/hi).^(1/3));
    % Only compensate floating-point sum error; preserve lower bounds.
    [~,i]=max(h-ell);h(i)=h(i)+T-sum(h);
end

function R=trajectory(P,h,N,b)
    fields={'p','q','qd','qdd','jerk','fk','sigma'};
    chunks=cell(numel(h),1);elapsed=0;
    for i=1:numel(h)
        S=segment(P(i,:),P(i+1,:),N,b);
        S.t=elapsed+h(i)*S.u;S.qd=S.qd/h(i);
        S.qdd=S.qdd/h(i)^2;S.jerk=S.jerk/h(i)^3;
        chunks{i}=S;elapsed=elapsed+h(i);
    end
    R.t=cell2mat(cellfun(@(s)s.t,chunks,'UniformOutput',false));
    for k=1:numel(fields)
        name=fields{k};R.(name)=cell2mat(cellfun(@(s)s.(name),chunks,'UniformOutput',false));
    end
end

function Q=jointPoints(q,b)
    shoulder=[0 0 b.z0];
    elbow=shoulder+b.L1*[cos(q(1))*cos(q(2)),sin(q(1))*cos(q(2)),sin(q(2))];
    tip=elbow+b.L2*[cos(q(1))*cos(q(2)+q(3)),sin(q(1))*cos(q(2)+q(3)),sin(q(2)+q(3))];
    Q=[0 0 0;shoulder;elbow;tip];
end

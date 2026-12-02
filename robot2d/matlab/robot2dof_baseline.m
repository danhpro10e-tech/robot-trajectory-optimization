%% BASELINE: Cartesian quintic + analytical IK, equal segment times
% Run this entire script. No additional toolbox is required.
% KINEMATIC simulation only: no motor dynamics or feedback controller.
% SI units: m, s, rad. Parameters below are illustrative, not hardware data.
clear; clc; close all;

L1 = 1.0; L2 = 0.8;
T = 10;
samplesPerSegment = 2001; % Repeat with 2001 to check convergence.
elbow = 1;               % +1 or -1; keep one IK branch.
animateRobot = false;
vLimit = [1.5 1.5];      % Illustrative limits [rad/s].
aLimit = [4 4];          % Illustrative limits [rad/s^2].
qMin = [-pi -pi]; qMax = [pi pi]; % Illustrative limits [rad].

% Five-point star: five vertices connected in crossing order.
% Change P to another M-by-2 array of consecutive vertices.
center = [0.9 0.2]; radius = 0.30;
angles = pi/2 + (0:4)'*2*pi/5;
vertices = center + radius*[cos(angles) sin(angles)];
P = vertices([1 3 5 2 4 1],:);
m = size(P,1)-1; h = T/m;
assert(L1>0 && L2>0 && T>0 && samplesPerSegment>=5);
assert(elbow==1 || elbow==-1);

time=[]; segment=[]; pos=[]; vel=[]; acc=[]; pjerk=[];
q=[]; qd=[]; qdd=[]; qddd=[]; sigmaMin=[];
for i=1:m
    u=linspace(0,1,samplesPerSegment)';
    s=10*u.^3-15*u.^4+6*u.^5;
    sd=(30*u.^2-60*u.^3+30*u.^4)/h;
    sdd=(60*u-180*u.^2+120*u.^3)/h^2;
    sj=(60-360*u+360*u.^2)/h^3;
    delta=P(i+1,:)-P(i,:);
    p=P(i,:)+s*delta; pv=sd*delta; pa=sdd*delta; pj=sj*delta;
    % Check the entire continuous straight segment, including inner hole.
    if dot(delta,delta)>0
        z=max(0,min(1,-dot(P(i,:),delta)/dot(delta,delta)));
    else
        z=0;
    end
    rmin=norm(P(i,:)+z*delta);
    rmax=max(norm(P(i,:)),norm(P(i+1,:)));
    assert(rmin>abs(L1-L2)+1e-8 && rmax<L1+L2-1e-8,...
        'Segment %d reaches an unreachable point or workspace boundary.',i);
    c2=(sum(p.^2,2)-L1^2-L2^2)/(2*L1*L2);
    assert(all(abs(c2)<=1+1e-12),'Unreachable point.');
    c2=max(-1,min(1,c2));
    q2=atan2(elbow*sqrt(1-c2.^2),c2);
    q1=atan2(p(:,2),p(:,1))-atan2(L2*sin(q2),L1+L2*cos(q2));
    qi=unwrap([q1 q2],[],1);
    if ~isempty(q)
        qi=qi+2*pi*round((q(end,:)-qi(1,:))/(2*pi));
    end
    dqi=zeros(size(qi)); ddqi=dqi; jqi=dqi; sm=zeros(size(u));
    for k=1:numel(u)
        a=qi(k,1); b=sum(qi(k,:));
        r1=L1*[cos(a);sin(a)]; r2=L2*[cos(b);sin(b)];
        n1=L1*[-sin(a);cos(a)]; n2=L2*[-sin(b);cos(b)];
        J=[n1+n2 n2]; sv=svd(J); sm(k)=sv(end);
        assert(sm(k)>1e-6,'Near singularity: relocate the drawing.');
        w=J\pv(k,:)';
        alpha=J\(pa(k,:)'+r1*w(1)^2+r2*sum(w)^2);
        beta=J\(pj(k,:)'+n1*w(1)^3+n2*sum(w)^3 ...
            +3*r1*w(1)*alpha(1)+3*r2*sum(w)*sum(alpha));
        dqi(k,:)=w'; ddqi(k,:)=alpha'; jqi(k,:)=beta';
    end
    % Keep both sides of every junction: duplicate time stamps intentional.
    time=[time;(i-1)*h+u*h]; segment=[segment;i*ones(size(u))];
    pos=[pos;p]; vel=[vel;pv]; acc=[acc;pa]; pjerk=[pjerk;pj];
    q=[q;qi]; qd=[qd;dqi]; qdd=[qdd;ddqi]; qddd=[qddd;jqi];
    sigmaMin=[sigmaMin;sm];
end

fk=[L1*cos(q(:,1))+L2*cos(sum(q,2)), ...
    L1*sin(q(:,1))+L2*sin(sum(q,2))];
err=sqrt(sum((fk-pos).^2,2));
% Distance to the assigned geometric segment (not another crossing edge).
geomErr=zeros(size(time));
for i=1:m
    ind=segment==i; d=P(i+1,:)-P(i,:);
    if dot(d,d)==0
        projection=repmat(P(i,:),sum(ind),1);
    else
        z=max(0,min(1,((fk(ind,:)-P(i,:))*d')/dot(d,d)));
        projection=P(i,:)+z*d;
    end
    geomErr(ind)=sqrt(sum((fk(ind,:)-projection).^2,2));
end
vPeak=max(abs(qd),[],1); aPeak=max(abs(qdd),[],1);
jPeak=max(abs(qddd),[],1);
vOK=all(vPeak<=vLimit+1e-10); aOK=all(aPeak<=aLimit+1e-10);
qOK=all(all(q>=qMin-1e-10 & q<=qMax+1e-10));
outDir=fullfile(pwd,'baseline_results_N2001');
if ~exist(outDir,'dir'), mkdir(outDir); end
fid=fopen(fullfile(outDir,'summary.txt'),'w');
assert(fid>=0,'Cannot write summary.txt.');
for stream=[1 fid]
    fprintf(stream,'BASELINE: CARTESIAN QUINTIC + ANALYTICAL IK\n');
    fprintf(stream,'KINEMATIC ONLY; limits are illustrative.\n');
    fprintf(stream,'L1=%.6g m, L2=%.6g m, T=%.6g s, segments=%d\n',L1,L2,T,m);
    fprintf(stream,'Samples per segment: %d\n',samplesPerSegment);
    fprintf(stream,'IK-FK max residual: %.9g m\n',max(err));
    fprintf(stream,'IK-FK RMS residual: %.9g m\n',sqrt(mean(err.^2)));
    fprintf(stream,'Max geometric residual: %.9g m\n',max(geomErr));
    fprintf(stream,'Peak joint velocity [rad/s]: %.9g %.9g\n',vPeak);
    fprintf(stream,'Peak joint acceleration [rad/s^2]: %.9g %.9g\n',aPeak);
    fprintf(stream,'Peak one-sided joint jerk [rad/s^3]: %.9g %.9g\n',jPeak);
    fprintf(stream,'Minimum sigma(J) [m/rad]: %.9g\n',min(sigmaMin));
    fprintf(stream,'Position/velocity/acceleration limits pass: %d %d %d\n',qOK,vOK,aOK);
    fprintf(stream,'Jerk at junctions has two one-sided values; timestamps repeat.\n');
end
fclose(fid);

data=table(time,segment,pos(:,1),pos(:,2),q(:,1),q(:,2), ...
    qd(:,1),qd(:,2),qdd(:,1),qdd(:,2),qddd(:,1),qddd(:,2),err,geomErr, ...
    'VariableNames',{'t_s','segment','x_m','y_m','q1_rad','q2_rad', ...
    'qd1_rad_s','qd2_rad_s','qdd1_rad_s2','qdd2_rad_s2', ...
    'jerk1_rad_s3','jerk2_rad_s3','IK_FK_residual_m','geometric_residual_m'});
writetable(data,fullfile(outDir,'trajectory.csv'));
save(fullfile(outDir,'baseline_data.mat'),'L1','L2','T','P','h', ...
    'samplesPerSegment','time','segment','pos','vel','acc','pjerk', ...
    'q','qd','qdd','qddd','fk','err','geomErr','sigmaMin', ...
    'vLimit','aLimit','qMin','qMax');

f1=figure('Name','Baseline geometry','Color','w');
plot(P(:,1),P(:,2),'k--o','LineWidth',1.3); hold on;
plot(fk(:,1),fk(:,2),'r-','LineWidth',1);
axis equal; grid on; xlabel('x [m]'); ylabel('y [m]');
legend('Desired polygon','FK reconstruction','Location','best');
title('Kinematic path verification');
saveas(f1,fullfile(outDir,'01_path.png'));
f2=figure('Name','Joint trajectories','Color','w');
arrays={q,qd,qdd,qddd}; labels={'q [rad]','velocity [rad/s]', ...
    'acceleration [rad/s^2]','one-sided jerk [rad/s^3]'};
for k=1:4
    subplot(4,1,k); plot(time,arrays{k},'LineWidth',1);
    grid on; ylabel(labels{k});
    if k==1, legend('Joint 1','Joint 2'); end
end
xlabel('t [s]'); saveas(f2,fullfile(outDir,'02_joints.png'));
f3=figure('Name','Residuals','Color','w');
subplot(2,1,1); plot(time,err*1e3); grid on;
ylabel('IK-FK [mm]'); title('Numerical residuals, not physical tracking errors');
subplot(2,1,2); plot(time,geomErr*1e3); grid on;
ylabel('Geometry [mm]'); xlabel('t [s]');
saveas(f3,fullfile(outDir,'03_residuals.png'));

if animateRobot
    figure('Name','2DOF animation','Color','w');
    plot(P(:,1),P(:,2),'k--'); hold on; axis equal; grid on;
    xlim([-0.2 L1+L2]); ylim([-0.8 1.3]);
    xlabel('x [m]'); ylabel('y [m]');
    arm=plot(nan,nan,'o-','LineWidth',3); trail=plot(nan,nan,'r-');
    stride=max(1,round(numel(time)/300));
    frames=unique([1:stride:numel(time),numel(time)]);
    for k=frames
        joint=L1*[cos(q(k,1)),sin(q(k,1))];
        set(arm,'XData',[0 joint(1) fk(k,1)],'YData',[0 joint(2) fk(k,2)]);
        set(trail,'XData',fk(1:k,1),'YData',fk(1:k,2));
        title(sprintf('Kinematic animation, t = %.2f s',time(k)));
        drawnow;
    end
end
fprintf('\nResults saved in: %s\n',outDir);
if ~(qOK && vOK && aOK)
    warning('Illustrative limits exceeded. Record the result before changing parameters.');
end

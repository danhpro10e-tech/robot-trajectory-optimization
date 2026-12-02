%% STEP 2: closed-loop 3R cube tracking with gravity and torque saturation
% Standalone script, Base MATLAB. Run the entire file.
% SI units. Simplified rigid rods and point payload; illustrative parameters.
clear;clc;close all;
robot.L1=.60;robot.L2=.50;robot.z0=.15;
V=[.60 0 .20]+.20*[0 0 0;1 0 0;1 1 0;0 1 0;0 0 1;1 0 1;1 1 1;0 1 1];
E=[1 2;2 3;3 4;4 1;5 6;6 7;7 8;8 5;1 5;2 6;3 7;4 8];
route=[1 2 3 4 1 5 6 2 6 7 3 7 8 4 8 5 1];P=V(route,:);
T=32;holdTime=2;Ts=.004;N=2001;hmin=.25;
vMax=[1.5 1.5 1.5];aMax=[4 4 4];Kp=[64;64;64];Kd=[16;16;16];
substeps=[2 4];animateRobot=true;
nom=makeParameters(robot,1,.8,.05,[.04;.04;.03]);
actual=makeParameters(robot,1.1,.88,.07,[.08;.08;.06]);
scenarioNames={'Matched_model','Mismatch_high_limit','Mismatch_low_limit'};
methodNames={'Equal_time','Minimax_jerk'};plants={nom,actual,actual};
limits={[Inf;Inf;Inf],[3;20;6],[.15;9;2.6]};
% No changes to gains, geometry, IK branch or initial state between methods.
modelValidation=checkDynamics(nom,actual);
C=zeros(16,1);ell=C;
for i=1:16
    S=segment(P(i,:),P(i+1,:),N,robot);
    C(i)=max(abs(S.jerk),[],'all');
    ell(i)=max([hmin,max(max(abs(S.qd),[],1)./vMax), ...
        max(sqrt(max(abs(S.qdd),[],1)./aMax))]);
end
assert(T>=sum(ell),'Infeasible total time for sampled kinematic limits.');
H=[repmat(T/16,16,1),allocate(C,ell,T)];
t=(0:round((T+holdTime)/Ts))'*Ts;
refs=cell(2,1);
for m=1:2,refs{m}=referenceAt(t,P,H(:,m),robot,T);end
baseDir=fileparts(mfilename('fullpath'));if isempty(baseDir),baseDir=pwd;end
outDir=fullfile(baseDir,['cube3d_tracking_' datestr(now,'yyyymmdd_HHMMSS')]);
if exist(outDir,'dir'),outDir=tempname(baseDir);end
mkdir(outDir);runs=cell(3,2);rowCells=cell(6,1);idx=0;
gravityPeak=zeros(3,3);
for s=1:3
    for m=1:2
        fprintf('Scenario %s, method %s\n',scenarioNames{s},methodNames{m});
        R=refs{m};
        coarse=simulate3R(t,R,nom,plants{s},limits{s},Kp,Kd,substeps(1),s>1);
        fine=simulate3R(t,R,nom,plants{s},limits{s},Kp,Kd,substeps(2),s>1);
        row=trackingMetrics(t,fine,R,P,T);rc=trackingMetrics(t,coarse,R,P,T);
        row.scenario=scenarioNames{s};row.method=methodNames{m};
        row.reference_peak_jerk_rad_s3=max(C./H(:,m).^3);
        row.integration_rms_difference_mm=abs(row.tracking_rms_mm-rc.tracking_rms_mm);
        row.integration_peak_difference_mm=abs(row.tracking_peak_mm-rc.tracking_peak_mm);
        row.integration_state_max_difference=max(abs(fine.x-coarse.x),[],'all');
        row.integration_check_pass= ...
            row.integration_rms_difference_mm<=max(1e-4,1e-3*row.tracking_rms_mm) && ...
            row.integration_peak_difference_mm<=max(1e-3,1e-3*row.tracking_peak_mm);
        idx=idx+1;rowCells{idx}=row;runs{s,m}=fine;
        for k=1:numel(t)
            [~,~,g]=dynamics(R.q(k,:)',zeros(3,1),plants{s});
            gravityPeak(s,:)=max(gravityPeak(s,:),abs(g)');
        end
        Q=table(t,R.p(:,1),R.p(:,2),R.p(:,3),fine.p(:,1),fine.p(:,2),fine.p(:,3), ...
            fine.tau(:,1),fine.tau(:,2),fine.tau(:,3),'VariableNames', ...
            {'t_s','xd_m','yd_m','zd_m','x_actual_m','y_actual_m','z_actual_m','tau1_Nm','tau2_Nm','tau3_Nm'});
        writetable(Q,fullfile(outDir,sprintf('trajectory_s%d_m%d.csv',s,m)));
        fprintf('  RMS %.6g mm; peak %.6g mm; saturation %.3g percent; integration pass %d\n', ...
            row.tracking_rms_mm,row.tracking_peak_mm,row.saturated_time_percent,row.integration_check_pass);
    end
end
results=struct2table(vertcat(rowCells{:}));
writetable(results,fullfile(outDir,'comparison_cube3d_tracking.csv'));
writetable(results(:,{'scenario','method','integration_rms_difference_mm', ...
    'integration_peak_difference_mm','integration_state_max_difference','integration_check_pass'}), ...
    fullfile(outDir,'integration_cube3d_tracking.csv'));
allocation=table((1:16)',C,ell,H(:,1),H(:,2),'VariableNames', ...
    {'segment','C_sampled','lower_time_s','equal_time_s','minimax_time_s'});
writetable(allocation,fullfile(outDir,'allocation_cube3d_tracking.csv'));
save(fullfile(outDir,'cube3d_tracking_data.mat'),'robot','V','E','route','P','T', ...
    'holdTime','Ts','nom','actual','Kp','Kd','substeps','scenarioNames','methodNames', ...
    'limits','H','C','ell','refs','runs','results','modelValidation','gravityPeak');
fid=fopen(fullfile(outDir,'summary_cube3d_tracking.txt'),'w');assert(fid>=0);
for stream=[1 fid]
    fprintf(stream,'3R CUBE: CLOSED-LOOP DYNAMICS WITH GRAVITY\n');
    fprintf(stream,'MATLAB %s; %s; %s\n',version,computer,datestr(now,31));
    fprintf(stream,'T=32 s drawing; final position held for 2 s; Ts=%.6g s; RK4 substeps=%d,%d\n',Ts,substeps);
    fprintf(stream,'Slender uniform rods: L1=.6, L2=.5 m; lc=L/2; I=m*L^2/12.\n');
    fprintf(stream,'Base yaw inertia I0=.03 kg*m^2; g=9.81 m/s^2. Axial rod inertia neglected.\n');
    fprintf(stream,'Nominal m1=1, m2=.8, point payload=.05 kg; actual=1.1,.88,.07 kg.\n');
    fprintf(stream,'Nominal B=[.04 .04 .03]; actual B=[.08 .08 .06] N*m*s/rad.\n');
    fprintf(stream,'Computed torque + PD, Kp=[64 64 64], Kd=[16 16 16], fixed for all tests.\n');
    fprintf(stream,'Exact state feedback, zero-order-held applied torque, common q0=reference, qd0=0.\n');
    fprintf(stream,'Mismatch disturbance=[.01*sin(2*pi*.7*t);.03*sin(2*pi*.5*t);.02*sin(2*pi*.9*t)] N*m.\n');
    fprintf(stream,'Finite limits are illustrative: high=[3 20 6], low=[.15 9 2.6] N*m.\n');
    fprintf(stream,'Dynamics checks: min eigenvalue=%.9g; relative Christoffel error=%.9g; gravity gradient error=%.9g N*m\n', ...
        modelValidation.min_eigenvalue,modelValidation.coriolis_relative_error,modelValidation.gravity_gradient_error);
    fprintf(stream,'Integration checks passed=%d/%d\n',nnz(results.integration_check_pass),height(results));
    for s=1:3
        fprintf(stream,'\n%s: sampled peak gravity=[%.6g %.6g %.6g] N*m; gravity-only limit pass=%d\n', ...
            scenarioNames{s},gravityPeak(s,:),all(gravityPeak(s,:)'<=limits{s}));
        a=(s-1)*2+(1:2);
        for m=1:2
            r=rowCells{a(m)};
            fprintf(stream,'%s: reference jerk=%.9g rad/s^3; tracking RMS=%.9g mm; peak=%.9g mm; contour RMS=%.9g mm\n', ...
                methodNames{m},r.reference_peak_jerk_rad_s3,r.tracking_rms_mm,r.tracking_peak_mm,r.contour_rms_mm);
            fprintf(stream,'  Saturation=%.6g percent; error at T=%.9g mm; after hold=%.9g mm; effort=%.9g N^2*m^2*s\n', ...
                r.saturated_time_percent,r.error_at_T_mm,r.error_after_hold_mm,r.torque_squared_integral_Nm2_s);
        end
        fprintf(stream,'Minimax tracking RMS reduction vs equal=%.6g percent (may be negative)\n', ...
            100*(1-results.tracking_rms_mm(a(2))/results.tracking_rms_mm(a(1))));
    end
    fprintf(stream,'\nRMS, peaks, contour, saturation and effort use drawing interval [0,T]; hold error is separate.\n');
    fprintf(stream,'Contour error is distance to the assigned finite segment, not the nearest cube edge.\n');
    fprintf(stream,'Gravity-only feasibility is necessary for holding at a pose, not a dynamic feasibility certificate.\n');
    fprintf(stream,'Integration checks keep Ts fixed; they do not test controller sampling convergence.\n');
    fprintf(stream,'No sensor noise, Kalman filter, motor bandwidth, elasticity, contact or collision model.\n');
    fprintf(stream,'Reference jerk is not actual jerk. Integral torque squared is effort, not electrical energy.\n');
    fprintf(stream,'No guarantee that minimax reference jerk improves tracking or torque effort.\n');
    fprintf(stream,'Source for controller: https://modernrobotics.northwestern.edu/nu-gm-book-resource/11-4-motion-control-with-torque-or-force-inputs-part-3-of-3/\n');
end
fclose(fid);disp(results);fprintf('Results saved in: %s\n',outDir);
colors=[0 .45 .74;.85 .33 .1];
f1=figure('Color','w');
for s=1:3
    subplot(3,2,2*s-1);hold on;grid on;axis equal;view(40,25);
    for e=1:12,plot3(V(E(e,:),1),V(E(e,:),2),V(E(e,:),3),'k:','HandleVisibility','off');end
    for m=1:2
        a=runs{s,m}.p;plot3(a(:,1),a(:,2),a(:,3),'Color',colors(m,:),'LineWidth',1);
    end
    title(strrep(scenarioNames{s},'_',' '));xlabel('x [m]');ylabel('y [m]');zlabel('z [m]');
    legend('Equal time','Minimax jerk','Location','best');
    subplot(3,2,2*s);hold on;grid on;
    for m=1:2
        err=1e3*sqrt(sum((runs{s,m}.p-refs{m}.p).^2,2));plot(t,err,'Color',colors(m,:));
    end
    xline(T,'k:');xlabel('t [s]');ylabel('Tracking error [mm]');xlim([0 T+holdTime]);
end
exportgraphics(f1,fullfile(outDir,'tracking_cube3d.png'),'Resolution',180);
f2=figure('Color','w');
for s=1:3
    for j=1:3
        subplot(3,3,(s-1)*3+j);hold on;grid on;
        for m=1:2,plot(t,runs{s,m}.tau(:,j),'Color',colors(m,:));end
        if isfinite(limits{s}(j)),yline(limits{s}(j),'k:');yline(-limits{s}(j),'k:');end
        title(sprintf('%s: joint %d',strrep(scenarioNames{s},'_',' '),j));
        xlabel('t [s]');ylabel('Torque [N*m]');
    end
end
exportgraphics(f2,fullfile(outDir,'torque_cube3d.png'),'Resolution',180);
f3=figure('Color','w');
fields={'tracking_rms_mm','contour_rms_mm','saturated_time_percent'};
labels={'Tracking RMS [mm]','Assigned-segment RMS [mm]','Saturated time [%]'};
for j=1:3
    subplot(3,1,j);Y=reshape(results.(fields{j}),2,3)';bh=bar(Y,'grouped');
    for m=1:2,bh(m).FaceColor=colors(m,:);end
    grid on;ylabel(labels{j});xticks(1:3);xticklabels(strrep(scenarioNames,'_',' '));
    legend('Equal time','Minimax jerk','Location','best');
end
exportgraphics(f3,fullfile(outDir,'comparison_cube3d_tracking.png'),'Resolution',180);
if animateRobot
    figure('Color','w');hold on;grid on;axis equal;view(40,25);
    xlabel('x [m]');ylabel('y [m]');zlabel('z [m]');
    xlim([-.15 1.15]);ylim([-.65 .65]);zlim([-.15 1.15]);
    for e=1:12,plot3(V(E(e,:),1),V(E(e,:),2),V(E(e,:),3),'k:');end
    arm=plot3(nan,nan,nan,'o-','LineWidth',4);tip=plot3(nan,nan,nan,'rx','MarkerSize',10);
    trail=animatedline('Color',colors(2,:),'LineWidth',1.5);S=runs{3,2};R=refs{2};prev=1;
    for k=unique([1:20:numel(t),numel(t)])
        if ~isgraphics(arm),break;end
        Q=jointPoints(S.x(k,1:3),robot);set(arm,'XData',Q(:,1),'YData',Q(:,2),'ZData',Q(:,3));
        set(tip,'XData',R.p(k,1),'YData',R.p(k,2),'ZData',R.p(k,3));
        addpoints(trail,S.p(prev:k,1),S.p(prev:k,2),S.p(prev:k,3));prev=k+1;
        title(sprintf('Actual robot: mismatch low limit, minimax, t=%.2f s',t(k)));
        drawnow;pause(.01);
    end
end

function p=makeParameters(b,m1,m2,mp,B)
    p=b;p.m1=m1;p.m2=m2;p.mp=mp;p.B=B;p.g=9.81;p.I0=.03;
    p.c1=b.L1/2;p.c2=b.L2/2;p.I1=m1*b.L1^2/12;p.I2=m2*b.L2^2/12;
end

function [M,c,g]=dynamics(q,v,p)
    % Lagrangian rigid-rod model. q2 is elevation, q3 relative elbow angle.
    a=q(2);b=q(2)+q(3);ca=cos(a);sa=sin(a);cb=cos(b);sb=sin(b);
    r=p.L1*ca+p.c2*cb;rt=p.L1*ca+p.L2*cb;
    r2=-p.L1*sa-p.c2*sb;r3=-p.c2*sb;
    rt2=-p.L1*sa-p.L2*sb;rt3=-p.L2*sb;
    A=(p.m1*p.c1^2+p.I1)*ca^2+p.m2*r^2+p.I2*cb^2+p.mp*rt^2+p.I0;
    A2=-2*(p.m1*p.c1^2+p.I1)*ca*sa+2*p.m2*r*r2-2*p.I2*cb*sb+2*p.mp*rt*rt2;
    A3=2*p.m2*r*r3-2*p.I2*cb*sb+2*p.mp*rt*rt3;
    D=p.m2*p.L1*p.c2+p.mp*p.L1*p.L2;
    M22=p.m1*p.c1^2+p.I1+p.m2*(p.L1^2+p.c2^2)+p.I2+ ...
        p.mp*(p.L1^2+p.L2^2)+2*D*cos(q(3));
    M23=p.m2*p.c2^2+p.I2+p.mp*p.L2^2+D*cos(q(3));
    M33=p.m2*p.c2^2+p.I2+p.mp*p.L2^2;
    M=[A 0 0;0 M22 M23;0 M23 M33];
    h=D*sin(q(3));
    c=[(A2*v(2)+A3*v(3))*v(1); ...
        -.5*A2*v(1)^2-h*(2*v(2)*v(3)+v(3)^2); ...
        -.5*A3*v(1)^2+h*v(2)^2];
    G1=p.m1*p.c1+(p.m2+p.mp)*p.L1;G2=p.m2*p.c2+p.mp*p.L2;
    g=[0;p.g*(G1*ca+G2*cb);p.g*G2*cb];
end

function U=potential(q,p)
    U=p.g*((p.m1*p.c1+(p.m2+p.mp)*p.L1)*sin(q(2))+ ...
        (p.m2*p.c2+p.mp*p.L2)*sin(q(2)+q(3)));
end

function report=checkDynamics(nom,actual)
    report.min_eigenvalue=Inf;report.coriolis_relative_error=0;report.gravity_gradient_error=0;
    models={nom,actual};step=1e-6;
    for pidx=1:2
        p=models{pidx};
        for n=1:20
            q=[.4*sin(n);.5+.6*sin(.7*n);-1.2+.6*cos(.4*n)];
            v=[.3*cos(n);.4*sin(.3*n);.5*cos(.8*n)];
            [M,c,g]=dynamics(q,v,p);dM=zeros(3,3,3);gn=zeros(3,1);
            report.min_eigenvalue=min(report.min_eigenvalue,min(eig(M)));
            for k=1:3
                dq=zeros(3,1);dq(k)=step;
                Mp=dynamics(q+dq,v,p);Mm=dynamics(q-dq,v,p);dM(:,:,k)=(Mp-Mm)/(2*step);
                gn(k)=(potential(q+dq,p)-potential(q-dq,p))/(2*step);
            end
            cn=zeros(3,1);
            for i=1:3
                for j=1:3
                    for k=1:3
                        cn(i)=cn(i)+.5*(dM(i,j,k)+dM(i,k,j)-dM(j,k,i))*v(j)*v(k);
                    end
                end
            end
            report.coriolis_relative_error=max(report.coriolis_relative_error,norm(c-cn)/max(1,norm(c)));
            report.gravity_gradient_error=max(report.gravity_gradient_error,norm(g-gn));
        end
    end
    assert(report.min_eigenvalue>0 && report.coriolis_relative_error<1e-6 && ...
        report.gravity_gradient_error<1e-6,'Dynamics consistency check failed.');
end

function R=referenceAt(t,P,h,b,T)
    ends=cumsum(h);n=numel(t);R.q=zeros(n,3);R.qd=R.q;R.qdd=R.q;R.p=R.q;R.seg=zeros(n,1);
    for k=1:n
        if t(k)>=T,i=numel(h);u=1;else
            i=find(t(k)<ends,1,'first');u=(t(k)-sum(h(1:i-1)))/h(i);
        end
        u=max(0,min(1,u));s=10*u^3-15*u^4+6*u^5;
        sd=(30*u^2-60*u^3+30*u^4)/h(i);sdd=(60*u-180*u^2+120*u^3)/h(i)^2;
        d=P(i+1,:)-P(i,:);pos=P(i,:)+s*d;q=inversePosition(pos',b);[~,J]=kinematics(q,b);
        vel=J\(sd*d');acc=J\(sdd*d'-hessian(q,vel,vel,b));
        R.q(k,:)=q';R.qd(k,:)=vel';R.qdd(k,:)=acc';R.p(k,:)=pos;R.seg(k)=i;
    end
end

function q=inversePosition(p,b)
    rho=hypot(p(1),p(2));z=p(3)-b.z0;
    D=(rho^2+z^2-b.L1^2-b.L2^2)/(2*b.L1*b.L2);
    assert(rho>1e-9 && abs(D)<1-1e-9,'Invalid IK point.');
    q3=atan2(-sqrt(1-D^2),D);
    q=[atan2(p(2),p(1));atan2(z,rho)-atan2(b.L2*sin(q3),b.L1+b.L2*cos(q3));q3];
end

function S=simulate3R(t,R,nom,plant,limit,Kp,Kd,nsub,disturb)
    n=numel(t);S.x=zeros(n,6);S.tau=zeros(n,3);S.command=S.tau;S.sat=false(n,1);
    S.x(1,:)=[R.q(1,:) R.qd(1,:)];
    for k=1:n
        x=S.x(k,:)';q=x(1:3);v=x(4:6);[M,c,g]=dynamics(q,v,nom);
        cmd=M*(R.qdd(k,:)'+Kp.*(R.q(k,:)'-q)+Kd.*(R.qd(k,:)'-v))+c+g+nom.B.*v;
        tau=max(-limit,min(limit,cmd));S.tau(k,:)=tau';S.command(k,:)=cmd';S.sat(k)=any(abs(cmd)>limit);
        if k==n,break;end
        dt=(t(k+1)-t(k))/nsub;
        for z=1:nsub
            tt=t(k)+(z-1)*dt;
            a=plantRhs(tt,x,tau,plant,disturb);bb=plantRhs(tt+dt/2,x+dt*a/2,tau,plant,disturb);
            cc=plantRhs(tt+dt/2,x+dt*bb/2,tau,plant,disturb);dd=plantRhs(tt+dt,x+dt*cc,tau,plant,disturb);
            x=x+dt*(a+2*bb+2*cc+dd)/6;
        end
        assert(all(isfinite(x)) && max(abs(x))<100,'Simulation diverged; inspect parameters.');
        S.x(k+1,:)=x';
    end
    q=S.x(:,1:3);rad=plant.L1*cos(q(:,2))+plant.L2*cos(q(:,2)+q(:,3));
    S.p=[rad.*cos(q(:,1)),rad.*sin(q(:,1)),plant.z0+plant.L1*sin(q(:,2))+plant.L2*sin(q(:,2)+q(:,3))];
end

function dx=plantRhs(t,x,tau,p,disturb)
    q=x(1:3);v=x(4:6);[M,c,g]=dynamics(q,v,p);d=zeros(3,1);
    if disturb,d=[.01*sin(2*pi*.7*t);.03*sin(2*pi*.5*t);.02*sin(2*pi*.9*t)];end
    dx=[v;M\(tau+d-c-g-p.B.*v)];
end

function row=trackingMetrics(t,S,R,P,T)
    use=t<=T+1e-10;tt=t(use);duration=tt(end)-tt(1);
    error=sqrt(sum((S.p-R.p).^2,2));idx=find(use);contour=zeros(numel(idx),1);
    for n=1:numel(idx)
        k=idx(n);i=R.seg(k);a=P(i,:);d=P(i+1,:)-a;
        u=max(0,min(1,dot(S.p(k,:)-a,d)/dot(d,d)));
        contour(n)=norm(S.p(k,:)-a-u*d);
    end
    row.tracking_rms_mm=1e3*sqrt(trapz(tt,error(use).^2)/duration);
    row.tracking_peak_mm=1e3*max(error(use));row.contour_rms_mm=1e3*sqrt(trapz(tt,contour.^2)/duration);
    row.error_at_T_mm=1e3*error(idx(end));row.error_after_hold_mm=1e3*error(end);
    intervals=find(t(1:end-1)<T-1e-10);dt=diff(t);
    row.saturated_time_percent=100*sum(dt(intervals).*double(S.sat(intervals)))/T;
    row.peak_tau1_Nm=max(abs(S.tau(use,1)));row.peak_tau2_Nm=max(abs(S.tau(use,2)));row.peak_tau3_Nm=max(abs(S.tau(use,3)));
    row.torque_squared_integral_Nm2_s=sum(dt(intervals).*sum(S.tau(intervals,:).^2,2));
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


function Q=jointPoints(q,b)
    shoulder=[0 0 b.z0];
    elbow=shoulder+b.L1*[cos(q(1))*cos(q(2)),sin(q(1))*cos(q(2)),sin(q(2))];
    tip=elbow+b.L2*[cos(q(1))*cos(q(2)+q(3)),sin(q(1))*cos(q(2)+q(3)),sin(q(2)+q(3))];
    Q=[0 0 0;shoulder;elbow;tip];
end

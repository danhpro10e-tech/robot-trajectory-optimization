%% STEP 3: isolate model errors and compare CT-PD with CT-PID + anti-windup
% Standalone, Base MATLAB. Run entire script. No sensor noise/Kalman filter.
clear;clc;close all;
robot.L1=.60;robot.L2=.50;robot.z0=.15;
V=[.60 0 .20]+.20*[0 0 0;1 0 0;1 1 0;0 1 0;0 0 1;1 0 1;1 1 1;0 1 1];
route=[1 2 3 4 1 5 6 2 6 7 3 7 8 4 8 5 1];P=V(route,:);
T=32;holdTime=6;Ts=.004;N=2001;hmin=.25;
vMax=[1.5 1.5 1.5];aMax=[4 4 4];
Kp=[64;64;64];Kd=[16;16;16];Ki=[64;64;64];Kaw=5;
substeps=[2 4]; % Fine checks on both combined-error cases only
nom=makeParameters(robot,1,.8,.05,[.04;.04;.03]);
actual=makeParameters(robot,1.1,.88,.07,[.08;.08;.06]);
modelValidation=checkDynamics(nom,actual);
assert(all(Ki>0 & Ki<Kd.*Kp),'Ideal matched-model Routh-Hurwitz condition failed.');
caseNames={'Matched','Inertia_only','Gravity_only','Friction_only', ...
    'Disturbance_only','Combined_high','Combined_low'};
methodNames={'Equal_time','Minimax_jerk'};
controllerNames={'CT_PD','CT_PID_AW'};
% Diagnostic cases switch model components independently; they are synthetic
% interventions, not assertions that mass can change without changing gravity.
worlds=cell(7,1);
for s=1:7
    w.dynP=nom;w.gravP=nom;w.B=nom.B;w.disturb=false;w.limit=[3;20;6];
    if s==1,w.limit=[Inf;Inf;Inf];end
    if s==2,w.dynP=actual;end
    if s==3,w.gravP=actual;end
    if s==4,w.B=actual.B;end
    if s==5,w.disturb=true;end
    if s>=6,w.dynP=actual;w.gravP=actual;w.B=actual.B;w.disturb=true;end
    if s==7,w.limit=[.15;9;2.6];end
    worlds{s}=w;
end
C=zeros(16,1);ell=C;
for i=1:16
    S=segment(P(i,:),P(i+1,:),N,robot);C(i)=max(abs(S.jerk),[],'all');
    ell(i)=max([hmin,max(max(abs(S.qd),[],1)./vMax), ...
        max(sqrt(max(abs(S.qdd),[],1)./aMax))]);
end
assert(T>=sum(ell),'Insufficient drawing time.');
H=[repmat(T/16,16,1),allocate(C,ell,T)];
t=(0:round((T+holdTime)/Ts))'*Ts;refs=cell(2,1);
for m=1:2,refs{m}=referenceAt(t,P,H(:,m),robot,T);end
baseDir=fileparts(mfilename('fullpath'));if isempty(baseDir),baseDir=pwd;end
outDir=fullfile(baseDir,['cube3d_step3_' datestr(now,'yyyymmdd_HHMMSS')]);
if exist(outDir,'dir'),outDir=tempname(baseDir);end
mkdir(outDir);runs=cell(7,2,2);rowCells=cell(28,1);idx=0;
for s=1:7
    for m=1:2
        for ctrl=1:2
            fprintf('[%d/28] %s | %s | %s\n',idx+1,caseNames{s},methodNames{m},controllerNames{ctrl});
            R=refs{m};w=worlds{s};
            coarse=simulateIntegral(t,R,nom,w,Kp,Kd,Ki,Kaw,ctrl,substeps(1));
            checked=s>=6;
            if checked
                fine=simulateIntegral(t,R,nom,w,Kp,Kd,Ki,Kaw,ctrl,substeps(2));
            else,fine=coarse;end
            row=trackingMetrics(t,fine,R,P,T);
            row.scenario=caseNames{s};row.method=methodNames{m};row.controller=controllerNames{ctrl};
            row.reference_peak_jerk_rad_s3=max(C./H(:,m).^3);
            use=t>=T+holdTime-1;err=1e3*sqrt(sum((fine.p-R.p).^2,2));
            row.last_second_hold_rms_mm=sqrt(trapz(t(use),err(use).^2)/(t(end)-t(find(use,1))));
            row.peak_integral_acceleration_rad_s2=max(abs(fine.integralAcceleration),[],'all');
            dt=diff(t);active=find(t(1:end-1)<T-1e-10);
            satj=sum(dt(active).*double(fine.satJoint(active,:)),1)/T*100;
            row.sat_joint1_percent=satj(1);row.sat_joint2_percent=satj(2);row.sat_joint3_percent=satj(3);
            row.integration_checked=checked;
            row.integration_rms_difference_mm=NaN;row.integration_peak_difference_mm=NaN;
            row.integration_state_max_difference=NaN;row.integration_check_pass=false;
            if checked
                rc=trackingMetrics(t,coarse,R,P,T);
                row.integration_rms_difference_mm=abs(row.tracking_rms_mm-rc.tracking_rms_mm);
                row.integration_peak_difference_mm=abs(row.tracking_peak_mm-rc.tracking_peak_mm);
                row.integration_state_max_difference=max(abs(fine.x-coarse.x),[],'all');
                row.integration_check_pass= ...
                    row.integration_rms_difference_mm<=max(1e-4,1e-3*row.tracking_rms_mm) && ...
                    row.integration_peak_difference_mm<=max(1e-3,1e-3*row.tracking_peak_mm);
            end
            idx=idx+1;rowCells{idx}=row;runs{s,m,ctrl}=fine;
            fprintf('  RMS %.6g mm; peak %.6g mm; hold RMS %.6g mm; saturation %.4g percent\n', ...
                row.tracking_rms_mm,row.tracking_peak_mm,row.last_second_hold_rms_mm,row.saturated_time_percent);
        end
    end
end
results=struct2table(vertcat(rowCells{:}));
writetable(results,fullfile(outDir,'comparison_step3.csv'));
diagnosis=results(strcmp(results.controller,'CT_PD'),:);
writetable(diagnosis,fullfile(outDir,'diagnosis_step3.csv'));
integration=results(results.integration_checked,{'scenario','method','controller', ...
    'integration_rms_difference_mm','integration_peak_difference_mm','integration_state_max_difference','integration_check_pass'});
writetable(integration,fullfile(outDir,'integration_step3.csv'));
allocation=table((1:16)',C,ell,H(:,1),H(:,2),'VariableNames', ...
    {'segment','C_sampled','lower_time_s','equal_time_s','minimax_time_s'});
writetable(allocation,fullfile(outDir,'allocation_step3.csv'));
save(fullfile(outDir,'step3_data.mat'),'robot','V','P','route','T','holdTime','Ts', ...
    'Kp','Kd','Ki','Kaw','nom','actual','worlds','H','C','ell','refs','runs','results', ...
    'caseNames','methodNames','controllerNames','modelValidation','substeps','-v7');
% Detailed time histories for combined cases; signed Cartesian errors retained.
for s=6:7
    for m=1:2
        for ctrl=1:2
            S=runs{s,m,ctrl};R=refs{m};err=1e3*(S.p-R.p);
            Q=table(t,err(:,1),err(:,2),err(:,3),S.tau(:,1),S.tau(:,2),S.tau(:,3), ...
                S.integralAcceleration(:,1),S.integralAcceleration(:,2),S.integralAcceleration(:,3), ...
                'VariableNames',{'t_s','ex_mm','ey_mm','ez_mm','tau1_Nm','tau2_Nm','tau3_Nm','w1_rad_s2','w2_rad_s2','w3_rad_s2'});
            writetable(Q,fullfile(outDir,sprintf('history_s%d_m%d_c%d.csv',s,m,ctrl)));
        end
    end
end
fid=fopen(fullfile(outDir,'summary_step3.txt'),'w');assert(fid>=0);
for stream=[1 fid]
    fprintf(stream,'STEP 3: ERROR ISOLATION AND CT-PID WITH BACK-CALCULATION\n');
    fprintf(stream,'MATLAB %s; %s; %s\n',version,computer,datestr(now,31));
    fprintf(stream,'Same cube and 16-segment route; T=32 s; hold=6 s; Ts=.004 s.\n');
    fprintf(stream,'Kp=[64 64 64] 1/s^2; Kd=[16 16 16] 1/s; Ki=[64 64 64] 1/s^3; Kaw=5 1/s.\n');
    fprintf(stream,'Integral state w has acceleration units; w0=0; no reset at segment junctions.\n');
    fprintf(stream,'cmd=Mhat*(qdd_ref+Kp*e+Kd*ed+w)+chat+ghat+Bhat*qd.\n');
    fprintf(stream,'PID_AW: wdot=Ki*e+Kaw*(Mhat\\(tau_applied-cmd)); explicit Euler at controller updates.\n');
    fprintf(stream,'No saturation means zero anti-windup correction. CT_PD keeps w=0.\n');
    fprintf(stream,'Ideal continuous matched error polynomial: s^3+16*s^2+64*s+64.\n');
    fprintf(stream,'Its stability does not certify the sampled, mismatched, saturated system.\n');
    fprintf(stream,'Nominal: m1=1,m2=.8,mp=.05 kg; B=[.04 .04 .03]. Actual: 1.1,.88,.07; B=[.08 .08 .06].\n');
    fprintf(stream,'L1=.6,L2=.5,z0=.15 m; uniform rods lc=L/2,I=m*L^2/12; yaw I0=.03; g=9.81.\n');
    fprintf(stream,'High limits=[3 20 6], low=[.15 9 2.6] N*m; matched case unlimited.\n');
    fprintf(stream,'Disturbance=[.01*sin(2*pi*.7*t);.03*sin(2*pi*.5*t);.02*sin(2*pi*.9*t)] N*m when enabled.\n');
    fprintf(stream,'Inertia_only: actual M,c; nominal gravity,B; no disturbance.\n');
    fprintf(stream,'Gravity_only: nominal M,c,B; actual gravity; no disturbance.\n');
    fprintf(stream,'Friction_only: nominal M,c,gravity; actual B; no disturbance.\n');
    fprintf(stream,'Disturbance_only: nominal model with disturbance. Combined: all actual components plus disturbance.\n');
    fprintf(stream,'Component-isolation cases are synthetic diagnostic interventions. Effects need not add linearly.\n');
    fprintf(stream,'Dynamics check min eigenvalue=%.9g; Christoffel error=%.9g; gravity gradient error=%.9g.\n', ...
        modelValidation.min_eigenvalue,modelValidation.coriolis_relative_error,modelValidation.gravity_gradient_error);
    fprintf(stream,'Integration checks (combined cases only): %d/%d passed; others NOT checked.\n', ...
        nnz(integration.integration_check_pass),height(integration));
    for s=1:7
        fprintf(stream,'\n%s\n',caseNames{s});
        for m=1:2
            a=(s-1)*4+(m-1)*2+(1:2);
            for ctrl=1:2
                r=rowCells{a(ctrl)};
                fprintf(stream,'%s | %s: RMS=%.9g mm; peak=%.9g mm; contour RMS=%.9g mm; hold RMS=%.9g mm; saturation=%.6g percent\n', ...
                    methodNames{m},controllerNames{ctrl},r.tracking_rms_mm,r.tracking_peak_mm, ...
                    r.contour_rms_mm,r.last_second_hold_rms_mm,r.saturated_time_percent);
            end
            fprintf(stream,'PID_AW RMS reduction vs PD=%.6g percent\n', ...
                100*(1-results.tracking_rms_mm(a(2))/results.tracking_rms_mm(a(1))));
        end
    end
    fprintf(stream,'\nDrawing metrics use [0,32] s; hold RMS uses [37,38] s, not an asymptotic steady-state claim.\n');
    fprintf(stream,'Same instantaneous initial state; every run starts w=0; gains fixed before comparing timing methods.\n');
    fprintf(stream,'No PID-without-AW arm in this experiment: improvements cannot be attributed to AW alone.\n');
    fprintf(stream,'No noise, state observer, contact, motor bandwidth, elasticity or collision checks.\n');
    fprintf(stream,'Reference jerk is unchanged by controller choice; torque squared integral is not electrical energy.\n');
    fprintf(stream,'No guarantee of better tracking. RK4 tests hold controller period fixed.\n');
    fprintf(stream,'Sources: Modern Robotics 11.4; MathWorks Anti-Windup Control Using PID Controller Block.\n');
end
fclose(fid);
% Error isolation: PD only, common limits for the isolated non-matched cases.
f1=figure('Color','w');
for m=1:2
    subplot(2,1,m);Y=zeros(7,2);
    for s=1:7
        a=(s-1)*4+(m-1)*2+(1:2);Y(s,:)=results.tracking_rms_mm(a)';
    end
    bar(Y,'grouped');grid on;xticks(1:7);xticklabels(strrep(caseNames,'_',' '));
    xtickangle(20);ylabel('Tracking RMS [mm]');title(strrep(methodNames{m},'_',' '));
    legend('CT-PD','CT-PID + anti-windup','Location','best');
end
exportgraphics(f1,fullfile(outDir,'diagnosis_step3.png'),'Resolution',180);
f2=figure('Color','w');
for s=6:7
    for m=1:2
        subplot(2,2,(s-6)*2+m);hold on;grid on;
        for ctrl=1:2
            err=1e3*sqrt(sum((runs{s,m,ctrl}.p-refs{m}.p).^2,2));plot(t,err,'LineWidth',1);
        end
        xline(T,'k:');xlabel('t [s]');ylabel('Tracking error [mm]');
        title(sprintf('%s / %s',strrep(caseNames{s},'_',' '),strrep(methodNames{m},'_',' ')));
        legend('CT-PD','CT-PID + anti-windup','Location','best');
    end
end
exportgraphics(f2,fullfile(outDir,'tracking_step3.png'),'Resolution',180);
f3=figure('Color','w');
for j=1:3
    subplot(3,1,j);hold on;grid on;
    for ctrl=1:2,plot(t,runs{7,2,ctrl}.tau(:,j));end
    yline(worlds{7}.limit(j),'k:');yline(-worlds{7}.limit(j),'k:');
    ylabel(sprintf('tau_%d [N*m]',j));xlabel('t [s]');
    legend('CT-PD','CT-PID + anti-windup','Location','best');
end
exportgraphics(f3,fullfile(outDir,'torque_step3.png'),'Resolution',180);
disp(results);fprintf('Results saved in: %s\n',outDir);

function S=simulateIntegral(t,R,nom,w,Kp,Kd,Ki,Kaw,ctrl,nsub)
    n=numel(t);S.x=zeros(n,6);S.tau=zeros(n,3);S.command=S.tau;
    S.integralAcceleration=S.tau;S.sat=false(n,1);S.satJoint=false(n,3);
    S.x(1,:)=[R.q(1,:) R.qd(1,:)];iw=zeros(3,1);
    for k=1:n
        x=S.x(k,:)';q=x(1:3);v=x(4:6);[M,c,g]=dynamics(q,v,nom);
        e=R.q(k,:)'-q;ed=R.qd(k,:)'-v;
        cmd=M*(R.qdd(k,:)'+Kp.*e+Kd.*ed+iw)+c+g+nom.B.*v;
        tau=max(-w.limit,min(w.limit,cmd));S.tau(k,:)=tau';S.command(k,:)=cmd';
        S.integralAcceleration(k,:)=iw';S.satJoint(k,:)=abs(cmd')>w.limit';S.sat(k)=any(S.satJoint(k,:));
        if k==n,break;end
        step=t(k+1)-t(k);
        if ctrl==2
            % Convert torque clipping error to acceleration coordinates.
            % Scalar Kaw applies after solving the full coupled mass matrix.
            iw=iw+step*(Ki.*e+Kaw*(M\(tau-cmd)));
        end
        dt=step/nsub;
        for z=1:nsub
            tt=t(k)+(z-1)*dt;
            a=componentRhs(tt,x,tau,w);b=componentRhs(tt+dt/2,x+dt*a/2,tau,w);
            cc=componentRhs(tt+dt/2,x+dt*b/2,tau,w);dd=componentRhs(tt+dt,x+dt*cc,tau,w);
            x=x+dt*(a+2*b+2*cc+dd)/6;
        end
        assert(all(isfinite([x;iw])) && max(abs(x))<100,'Simulation diverged.');
        S.x(k+1,:)=x';
    end
    p=nom;q=S.x(:,1:3);rad=p.L1*cos(q(:,2))+p.L2*cos(q(:,2)+q(:,3));
    S.p=[rad.*cos(q(:,1)),rad.*sin(q(:,1)),p.z0+p.L1*sin(q(:,2))+p.L2*sin(q(:,2)+q(:,3))];
end

function dx=componentRhs(t,x,tau,w)
    q=x(1:3);v=x(4:6);[M,c,g]=dynamics(q,v,w.dynP);
    % Only evaluate a second gravity model for the isolated inertia/gravity cases.
    if w.dynP.m1~=w.gravP.m1 || w.dynP.m2~=w.gravP.m2 || w.dynP.mp~=w.gravP.mp
        [~,~,g]=dynamics(q,v,w.gravP);
    end
    d=zeros(3,1);if w.disturb,d=[.01*sin(2*pi*.7*t);.03*sin(2*pi*.5*t);.02*sin(2*pi*.9*t)];end
    dx=[v;M\(tau+d-c-g-w.B.*v)];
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

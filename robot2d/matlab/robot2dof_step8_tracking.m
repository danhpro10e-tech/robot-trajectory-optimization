%% STEP 8: closed-loop tracking with rigid-body dynamics and torque limits
% Standalone: Run the entire script. No extra toolbox or MAT input required.
% Horizontal-plane drawing: gravity produces no torque about the joint axes.
% Link masses, friction, payload, gains and torque limits are illustrative.
% Same controller, initial state and disturbance for all timing methods.
% Dynamics: M(q)*qdd + coriolis(q,qd) + B*qd + g(q) = tau + disturbance.
% Sampled computed torque control; zero-order-hold torque; RK4 integration.
% References: Modern Robotics, Chapters 8 and 11.4.
clear; clc; close all;
P=[0.60 0.05;1.20 0.05;1.20 0.35;0.60 0.35;0.60 0.05];
T=10; Ts=0.002; sampleN=2001; hmin=0.25;
animateRobot=true; % Actual arm and reference arm after simulation.
vLimit=[1.5 1.5]; aLimit=[4 4]; Kp=[64;64]; Kd=[16;16];
nom=parameters(1.0,0.8,0,[0.04;0.03]);
actual=parameters(1.2,0.92,0.15,[0.08;0.06]);
scenarioNames={'Matched_model','Mismatch_high_limit','Mismatch_low_limit'};
methodNames={'Equal_time','Length_proportional','Minimax_jerk'};
plants={nom,actual,actual}; limits={[Inf;Inf],[3;1.5],[0.65;0.35]};
substeps=[2 4]; % Refine only the integrator; controller Ts remains unchanged.
verifyDynamics(nom); verifyDynamics(actual);
[C,V,A]=pathConstants(P,sampleN,nom);
ell=max([hmin*ones(4,1),max(V./vLimit,[],2),max(sqrt(A./aLimit),[],2)],[],2);
L=sqrt(sum(diff(P).^2,2));
H=[ones(4,1)*T/4,T*L/sum(L),allocate(C,ell,T)];
t=(0:round(T/Ts))'*Ts; t(end)=T; refs=cell(3,1);
for m=1:3
    refs{m}=buildReference(t,P,H(:,m),nom);
end
baseDir=fileparts(mfilename('fullpath')); if isempty(baseDir), baseDir=pwd; end
outDir=fullfile(baseDir,['step8_tracking_' datestr(now,'yyyymmdd_HHMMSS')]);
if exist(outDir,'dir'),outDir=tempname(baseDir);end
mkdir(outDir); rowCells=cell(numel(scenarioNames)*numel(methodNames),1);
runs=cell(3,3); validation=struct([]); idx=0;
for s=1:3
    for m=1:3
        fprintf('Scenario %s, method %s\n',scenarioNames{s},methodNames{m});
        R=refs{m};
        coarse=simulate(t,R,nom,plants{s},limits{s},Kp,Kd,substeps(1),s>1);
        fine=simulate(t,R,nom,plants{s},limits{s},Kp,Kd,substeps(2),s>1);
        mc=metrics(t,coarse,R,P); mf=metrics(t,fine,R,P);
        idx=idx+1; row=mf; row.scenario=scenarioNames{s};row.method=methodNames{m};
        row.reference_peak_jerk_rad_s3=max(C./H(:,m).^3);
        row.reference_limits_pass=all(H(:,m)>=ell-1e-10);
        row.integration_rms_difference_mm=abs(mc.tracking_rms_mm-mf.tracking_rms_mm);
        row.integration_peak_difference_mm=abs(mc.tracking_peak_mm-mf.tracking_peak_mm);
        row.integration_check_pass=row.integration_rms_difference_mm<=max(1e-4,1e-3*mf.tracking_rms_mm) && ...
            row.integration_peak_difference_mm<=max(1e-3,1e-3*mf.tracking_peak_mm);
        rowCells{idx}=row;
        validation(idx).scenario=scenarioNames{s};validation(idx).method=methodNames{m};
        validation(idx).coarse_rms_mm=mc.tracking_rms_mm;validation(idx).fine_rms_mm=mf.tracking_rms_mm;
        validation(idx).integration_check_pass=row.integration_check_pass;
        runs{s,m}=fine;
        Q=table(t,R.p(:,1),R.p(:,2),fine.p(:,1),fine.p(:,2), ...
            fine.x(:,1),fine.x(:,2),fine.tau(:,1),fine.tau(:,2), ...
            'VariableNames',{'t_s','xd_m','yd_m','x_actual_m','y_actual_m', ...
            'q1_actual_rad','q2_actual_rad','tau1_Nm','tau2_Nm'});
        writetable(Q,fullfile(outDir,sprintf('trajectory_s%d_m%d.csv',s,m)));
        fprintf('  RMS %.6g mm; peak %.6g mm; saturation %.3g percent; integration pass %d\n', ...
            mf.tracking_rms_mm,mf.tracking_peak_mm,mf.saturated_time_percent,row.integration_check_pass);
    end
end
% Concatenate complete result records after all fields have been assigned.
% An empty fieldless struct cannot accept a populated struct by index.
rows=vertcat(rowCells{1:idx});
results=struct2table(rows); integrationCheck=struct2table(validation);
assert(all(isfinite(results.tracking_rms_mm)),'Non-finite simulation result.');
% Do not assert that minimax tracking is superior: the experiment must decide.
writetable(results,fullfile(outDir,'comparison_step8.csv'));
writetable(integrationCheck,fullfile(outDir,'integration_step8.csv'));
allocation=table((1:4)',L,C,ell,H(:,1),H(:,2),H(:,3),'VariableNames', ...
    {'segment','length_m','normalized_jerk_rad','lower_time_s','equal_s','length_s','minimax_s'});
writetable(allocation,fullfile(outDir,'allocation_step8.csv'));
save(fullfile(outDir,'step8_data.mat'),'P','T','Ts','sampleN','nom','actual', ...
    'Kp','Kd','limits','scenarioNames','methodNames','H','C','ell','refs','runs', ...
    'results','integrationCheck','substeps','vLimit','aLimit');
fid=fopen(fullfile(outDir,'summary_step8.txt'),'w');assert(fid>=0);
for stream=[1 fid]
    fprintf(stream,'STEP 8: CLOSED-LOOP TRACKING WITH DYNAMICS\n');
    fprintf(stream,'MATLAB %s; %s; %s\n',version,computer,datestr(now,31));
    fprintf(stream,'Horizontal plane; g=0 in joint dynamics; rigid links; ideal torque actuation.\n');
    fprintf(stream,'L1=1 m; L2=0.8 m; T=10 s; Ts=%.6g s; RK4 substeps=%d,%d\n',Ts,substeps);
    fprintf(stream,'Kp=[64 64] 1/s^2; Kd=[16 16] 1/s. Gains fixed for every run.\n');
    fprintf(stream,'Nominal m1=1, m2=0.8 kg, payload=0; actual m1=1.2, m2=0.92, payload=0.15 kg.\n');
    fprintf(stream,'Uniform rods; link center-of-mass inertia I=m*L^2/12.\n');
    fprintf(stream,'Nominal viscous B=[0.04 0.03]; actual B=[0.08 0.06] N*m*s/rad.\n');
    fprintf(stream,'Mismatch disturbance: [0.03*sin(2*pi*0.7*t);0.02*sin(2*pi*0.5*t)] N*m.\n');
    fprintf(stream,'Initial q equals the common initial reference; initial qd=[0 0].\n');
    fprintf(stream,'Torque limits: matched=[Inf Inf]; high=[3 1.5]; low=[0.65 0.35] N*m.\n');
    fprintf(stream,'Integrator convergence checks: %d/%d\n',nnz(results.integration_check_pass),height(results));
    for s=1:3
        a=(s-1)*3+(1:3); fprintf(stream,'\n%s\n',scenarioNames{s});
        for m=1:3
            r=rows(a(m));fprintf(stream,'%s: tracking RMS %.9g mm; peak %.9g mm; contour RMS %.9g mm; saturation %.6g percent\n', ...
                methodNames{m},r.tracking_rms_mm,r.tracking_peak_mm,r.contour_rms_mm,r.saturated_time_percent);
        end
        base=rows(a(1));opt=rows(a(3));
        if base.tracking_rms_mm>1e-9
            fprintf(stream,'Minimax RMS change vs equal: %.9g percent (positive means reduction)\n', ...
                100*(1-opt.tracking_rms_mm/base.tracking_rms_mm));
        end
    end
    fprintf(stream,'\nTracking compares desired and actual position at the SAME TIME.\n');
    fprintf(stream,'Contour error uses distance to the assigned segment, a different metric.\n');
    fprintf(stream,'Integral tau^2 is control effort, not energy. Absolute mechanical work is not electrical energy.\n');
    fprintf(stream,'Torques are held between updates. Do not interpret finite differences as certified actual jerk.\n');
    fprintf(stream,'Motor electrical dynamics, compliance, contact forces, sensor noise and delay are not modeled.\n');
    fprintf(stream,'No claim of hardware validation or guaranteed tracking improvement from minimax jerk.\n');
end
fclose(fid);
figure('Color','w','Name','Closed-loop tracking');
for s=1:3
    subplot(3,2,2*s-1);plot(P(:,1),P(:,2),'k--o','DisplayName','Desired polygon');hold on;
    for m=1:3,plot(runs{s,m}.p(:,1),runs{s,m}.p(:,2),'DisplayName',methodNames{m});end
    axis equal;grid on;xlabel('x [m]');ylabel('y [m]');title(scenarioNames{s},'Interpreter','none');
    if s==1,legend('Location','best','Interpreter','none');end
    subplot(3,2,2*s);hold on;
    for m=1:3
        err=sqrt(sum((runs{s,m}.p-refs{m}.p).^2,2))*1e3;
        plot(t,err,'DisplayName',methodNames{m});
    end
    grid on;xlabel('t [s]');ylabel('Tracking error [mm]');
end
saveas(gcf,fullfile(outDir,'tracking_step8.png'));
figure('Color','w','Name','Tracking metrics');
subplot(2,1,1);bar(reshape(results.tracking_rms_mm,3,3)');grid on;
set(gca,'XTickLabel',scenarioNames,'TickLabelInterpreter','none');ylabel('Tracking RMS [mm]');
legend(methodNames,'Interpreter','none','Location','best');
subplot(2,1,2);bar(reshape(results.saturated_time_percent,3,3)');grid on;
set(gca,'XTickLabel',scenarioNames,'TickLabelInterpreter','none');ylabel('Saturated time [%]');
saveas(gcf,fullfile(outDir,'comparison_step8.png'));
figure('Color','w','Name','Applied torque in low-limit scenario');
for j=1:2
    subplot(2,1,j);hold on;
    for m=1:3,plot(t,runs{3,m}.tau(:,j),'DisplayName',methodNames{m});end
    yline(limits{3}(j),'k:');yline(-limits{3}(j),'k:');grid on;
    ylabel(sprintf('Torque %d [N*m]',j));if j==1,legend('Interpreter','none');end
end
xlabel('t [s]');saveas(gcf,fullfile(outDir,'torque_step8.png'));
if animateRobot
    S=runs{3,3};R=refs{3}; % Low torque limit, minimax timing.
    figure('Color','w','Name','Actual robot with feedback');
    plot(P(:,1),P(:,2),'k--');hold on;axis equal;grid on;
    xlim([-0.15 1.8]);ylim([-1.1 0.8]);xlabel('x [m]');ylabel('y [m]');
    desired=plot(nan,nan,'--','Color',[0.6 0.6 0.6],'LineWidth',2);
    arm=plot(nan,nan,'o-','LineWidth',3);trail=plot(nan,nan,'r-');
    legend('Desired polygon','Reference arm','Actual arm','Actual tip path','Location','best');
    for k=unique([1:20:numel(t),numel(t)])
        qr=R.q(k,:);qa=S.x(k,1:2);
        jr=nom.L1*[cos(qr(1)),sin(qr(1))];ja=actual.L1*[cos(qa(1)),sin(qa(1))];
        set(desired,'XData',[0 jr(1) R.p(k,1)],'YData',[0 jr(2) R.p(k,2)]);
        set(arm,'XData',[0 ja(1) S.p(k,1)],'YData',[0 ja(2) S.p(k,2)]);
        set(trail,'XData',S.p(1:k,1),'YData',S.p(1:k,2));
        title(sprintf('Actual feedback simulation: t=%.2f s, error=%.3f mm', ...
            t(k),1e3*norm(R.p(k,:)-S.p(k,:))));drawnow;
    end
end
disp(results);fprintf('\nResults saved in: %s\n',outDir);
if ~all(results.integration_check_pass)
    warning('Integration check failed. Refine integration before interpreting performance.');
end

function p=parameters(m1,m2,payload,B)
    p.L1=1;p.L2=0.8;p.lc1=0.5;p.lc2=0.4;p.m1=m1;p.m2=m2;
    p.I1=m1*p.L1^2/12;p.I2=m2*p.L2^2/12;p.payload=payload;p.B=B;p.g=0;
end

function [M,bias,Cmat]=model(q,v,p)
    b=p.L1*(p.m2*p.lc2+p.payload*p.L2);
    d=p.I2+p.m2*p.lc2^2+p.payload*p.L2^2;
    a=p.I1+p.I2+p.m1*p.lc1^2+p.m2*(p.L1^2+p.lc2^2)+p.payload*(p.L1^2+p.L2^2);
    M=[a+2*b*cos(q(2)),d+b*cos(q(2));d+b*cos(q(2)),d];
    k=b*sin(q(2));Cmat=[-k*v(2),-k*(v(1)+v(2));k*v(1),0];
    g=p.g*[(p.m1*p.lc1+p.m2*p.L1+p.payload*p.L1)*cos(q(1)) + ...
        (p.m2*p.lc2+p.payload*p.L2)*cos(sum(q)); ...
        (p.m2*p.lc2+p.payload*p.L2)*cos(sum(q))];
    bias=Cmat*v+p.B.*v+g;
end

function verifyDynamics(p)
    for theta=linspace(-2.8,2.8,31)
        q=[0.3;theta];v=[0.2;-0.4];[M,~,C]=model(q,v,p);
        assert(min(eig(M))>0,'Mass matrix must be positive definite.');
        eps=1e-6;[Mp,~]=model(q+eps*v,v,p);[Mm,~]=model(q-eps*v,v,p);
        A=(Mp-Mm)/(2*eps)-2*C;
        assert(norm(A+A','fro')<1e-7,'Energy-structure check failed.');
    end
end

function [C,V,A]=pathConstants(P,N,p)
    C=zeros(4,1);V=zeros(4,2);A=zeros(4,2);
    for i=1:4
        for u=linspace(0,1,N)
            [~,v,a,j]=segmentReference(u,1,P(i,:),P(i+1,:),p);
            C(i)=max(C(i),max(abs(j)));V(i,:)=max(V(i,:),abs(v'));
            A(i,:)=max(A(i,:),abs(a'));
        end
    end
end

function h=allocate(C,ell,T)
    assert(T>=sum(ell),'No feasible allocation.');
    if abs(T-sum(ell))<1e-12,h=ell;return;end
    lo=0;hi=max(C./ell.^3);
    for k=1:120
        z=(lo+hi)/2;if sum(max(ell,(C/z).^(1/3)))>T,lo=z;else,hi=z;end
    end
    h=max(ell,(C/hi).^(1/3));
end

function R=buildReference(t,P,h,p)
    n=numel(t);R.q=zeros(n,2);R.qd=R.q;R.qdd=R.q;R.p=R.q;R.segment=zeros(n,1);
    edges=[0;cumsum(h)];
    for k=1:n
        i=find(t(k)<edges(2:end),1);if isempty(i),i=numel(h);end
        u=max(0,min(1,(t(k)-edges(i))/h(i)));
        [q,v,a,~,pos]=segmentReference(u,h(i),P(i,:),P(i+1,:),p);
        R.q(k,:)=q';R.qd(k,:)=v';R.qdd(k,:)=a';R.p(k,:)=pos';R.segment(k)=i;
    end
end

function [q,v,a,j,pos]=segmentReference(u,h,P1,P2,p)
    delta=(P2-P1)';s=10*u^3-15*u^4+6*u^5;
    sd=(30*u^2-60*u^3+30*u^4)/h;sdd=(60*u-180*u^2+120*u^3)/h^2;
    sj=(60-360*u+360*u^2)/h^3;pos=P1'+s*delta;
    c2=(pos'*pos-p.L1^2-p.L2^2)/(2*p.L1*p.L2);
    assert(abs(c2)<1-1e-8,'Unreachable or singular reference.');
    q2=atan2(sqrt(1-c2^2),c2);
    q1=atan2(pos(2),pos(1))-atan2(p.L2*sin(q2),p.L1+p.L2*cos(q2));q=[q1;q2];
    r1=p.L1*[cos(q1);sin(q1)];r2=p.L2*[cos(sum(q));sin(sum(q))];
    n1=[-r1(2);r1(1)];n2=[-r2(2);r2(1)];J=[n1+n2,n2];
    v=J\(sd*delta);a=J\(sdd*delta+r1*v(1)^2+r2*sum(v)^2);
    j=J\(sj*delta+n1*v(1)^3+n2*sum(v)^3+3*r1*v(1)*a(1)+3*r2*sum(v)*sum(a));
end

function S=simulate(t,R,nom,plant,limit,Kp,Kd,nsub,disturb)
    n=numel(t);S.x=zeros(n,4);S.tau=zeros(n,2);S.command=zeros(n,2);S.sat=false(n,1);
    S.x(1,:)=[R.q(1,:),R.qd(1,:)];
    for k=1:n
        x=S.x(k,:)';q=x(1:2);v=x(3:4);[M,bias]=model(q,v,nom);
        command=M*(R.qdd(k,:)'+Kp.*(R.q(k,:)'-q)+Kd.*(R.qd(k,:)'-v))+bias;
        tau=max(-limit,min(limit,command));S.command(k,:)=command';S.tau(k,:)=tau';
        S.sat(k)=any(abs(command)>limit);
        if k==n,break;end
        dt=(t(k+1)-t(k))/nsub;
        for z=1:nsub
            tt=t(k)+(z-1)*dt;
            k1=rhs(tt,x,tau,plant,disturb);k2=rhs(tt+dt/2,x+dt*k1/2,tau,plant,disturb);
            k3=rhs(tt+dt/2,x+dt*k2/2,tau,plant,disturb);k4=rhs(tt+dt,x+dt*k3,tau,plant,disturb);
            x=x+dt*(k1+2*k2+2*k3+k4)/6;
        end
        assert(all(isfinite(x)) && max(abs(x))<100,'Simulation diverged.');
        S.x(k+1,:)=x';
    end
    q=S.x(:,1:2);S.p=[plant.L1*cos(q(:,1))+plant.L2*cos(sum(q,2)), ...
        plant.L1*sin(q(:,1))+plant.L2*sin(sum(q,2))];
end

function dx=rhs(t,x,tau,p,disturb)
    q=x(1:2);v=x(3:4);[M,bias]=model(q,v,p);d=zeros(2,1);
    if disturb,d=[0.03*sin(2*pi*0.7*t);0.02*sin(2*pi*0.5*t)];end
    dx=[v;M\(tau+d-bias)];
end

function m=metrics(t,S,R,P)
    duration=t(end)-t(1);e=S.p-R.p;distance=sqrt(sum(e.^2,2));
    m.tracking_rms_mm=1e3*sqrt(trapz(t,distance.^2)/duration);
    m.tracking_peak_mm=1e3*max(distance);m.final_error_mm=1e3*distance(end);
    contour=zeros(size(t));
    for i=1:size(P,1)-1
        k=R.segment==i;d=P(i+1,:)-P(i,:);
        u=max(0,min(1,((S.p(k,:)-P(i,:))*d')/dot(d,d)));
        contour(k)=sqrt(sum((S.p(k,:)-(P(i,:)+u*d)).^2,2));
    end
    m.contour_rms_mm=1e3*sqrt(trapz(t,contour.^2)/duration);
    eq=R.q-S.x(:,1:2);jr=sqrt(trapz(t,eq.^2,1)/duration);
    m.joint1_rms_rad=jr(1);m.joint2_rms_rad=jr(2);
    peak=max(abs(S.tau(1:end-1,:)),[],1);m.peak_tau1_Nm=peak(1);m.peak_tau2_Nm=peak(2);
    dt=diff(t);m.saturated_time_percent=100*sum(double(S.sat(1:end-1)).*dt)/duration;
    effort=sum(sum(S.tau(1:end-1,:).^2,2).*dt);m.torque_squared_integral_Nm2_s=effort;
    % Applied torque is ZOH, so calculate work using its constant interval value.
    dq=diff(S.x(:,1:2),1,1);m.net_mechanical_work_J=sum(S.tau(1:end-1,:).*dq,'all');
    m.absolute_work_approx_J=sum(abs(S.tau(1:end-1,:).*dq),'all');
end

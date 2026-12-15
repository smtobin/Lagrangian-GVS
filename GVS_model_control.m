function GVS_model_control()

    function Phi=Strain_Modes(s)
        if s<=L/2
        Phi=[[0;0;0;1;0;0],...
             [0;0;0;0;1;0],...
             [0;0;0;0;0;0]];
%             [0;0;0;s;0;0],...
%             [0;0;0;0;s;0],...
%             [0;0;0;0;0;s],...
%             [0;0;0;s^2;0;0],...
%             [0;0;0;0;s^2;0],...
%            [0;0;0;0;0;s^2]];
        else
        Phi=[[0;0;0;0;0;0],...
             [0;0;0;0;0;0],...
             [0;0;0;0;1;0]];
%             [0;0;0;s;0;0],...
%             [0;0;0;0;s;0],...
%             [0;0;0;0;0;s],...
%             [0;0;0;s^2;0;0],...
%             [0;0;0;0;s^2;0],...
%            [0;0;0;0;0;s^2]];
        end
    end

    function xihat=hat6(xi)
        xihat=[    0, -xi(6), xi(5), xi(1);
               xi(6),      0,-xi(4), xi(2);
              -xi(5),  xi(4),     0, xi(3);
              0,0,0,0];
    end

    function uhat=hat3(u)
        uhat=[    0, -u(3), u(2);
               u(3),      0,-u(1);
              -u(2),  u(1),     0];
    end

    function adxi=ad(xi)
        v=xi(1:3); vhat=hat3(v); u=xi(4:6); uhat=hat3(u);
        adxi=[ uhat, vhat; 
               zeros(3,3), uhat];
    end

    function adbarW=adbar(W)
        f=W(1:3); fhat=hat3(f); m=W(4:6); mhat=hat3(m);
        adbarW=-[ zeros(3,3), fhat; 
               fhat, mhat];
    end

    function [r,r_prime]=tendon_info(s)
        r=[[0;rad;0],[rad;0;0],[rad;0;0]];
        r_prime=[[0;0;0],[0;0;0],[0;0;0]];
    end 

    function Aq_prime=Actuation(s,q)
        Phi=Strain_Modes(s);
        xi=Phi*q+xi_star;
        [r,r_prime]=tendon_info(s);
        t=zeros(3,n_tendons);
        Aq_prime=zeros(n,n_tendons);
        for i=1:n_tendons
            t(:,i)=r_prime(:,i)+[eye(3), hat3(r(:,i)).']*xi;
            t(:,i)=t(:,i)/norm(t(:,i));
            %Qa_prime=Qa_prime-Phi.'*[eye(3);hat3(r(:,i))]*t(:,i)*tau(i);
            Aq_prime(:,i)=-Phi.'*[eye(3);hat3(r(:,i))]*t(:,i);
        end
        if s>L/2
            Aq_prime(:,1:2)=zeros(n,2);
        end
    end

    function x_prime=DynamicsODE_with_Christoffel_C(s,x)

        T=reshape(x(1:16),4,4); 
        x(1:16)=[];
        J=reshape(x(1:6*n),6,n); 
        x(1:6*n)=[];
        Jdot=reshape(x(1:6*n),6,n);

        Phi=Strain_Modes(s);
        xi=Phi*q+xi_star;
        xidot=Phi*qd;
        adxi=ad(xi);
        adxidot=ad(xidot);
        V=J*qd;
        adV=ad(V);
        adbarMV=adbar(Md*V);

        R=T(1:3,1:3);
        wb=[R.'*a_grav*rho*Area;0;0;0];

        T_prime=T*hat6(xi);
        J_prime=Phi-adxi*J;
        Jdot_prime=-adxidot*J-adxi*Jdot;
        M_prime=J.'*Md*J;
        Mdot_prime=Jdot.'*Md*J+J.'*Md*Jdot;
        C_prime=J.'*(Md*Jdot+Md*adV*J-adV.'*Md*J);
        Cc_prime=J.'*Md*Jdot+1/2*J.'*(Md*adV-adV.'*Md+adbarMV)*J;
        %if Christoffel
            %A_prime=adV*Phi-adxidot*J-adxi*A;
            %Cc_prime=1/2*J.'*(Md*A-adV.'*Md*J+adbarMV*J);
        %else
            %A_prime=adV*Phi-adxi*A;
            %C_prime=J.'*(Md*A-adV.'*Md*J);
        %end
        
        Aq_prime=Actuation(s,q);

        Q_prime=J.'*wb;
        PE_prime=1/2*(xi-xi_star).'*Kd*(xi-xi_star)-T(1:3,4).'*a_grav*rho*Area;
        KE_prime=1/2*V.'*Md*V;

        x_prime=[   reshape(T_prime,16,1);
                    reshape(J_prime,6*n,1);
                    reshape(Jdot_prime,6*n,1);
                    reshape(M_prime,n*n,1);
                    reshape(Mdot_prime,n*n,1);
                    reshape(C_prime,n*n,1);
                    reshape(Cc_prime,n*n,1);
                    Q_prime;
                    reshape(Aq_prime,n*n_tendons,1);
                    PE_prime;KE_prime];
    end

    function [t,Y]=RK4(ODE,t1,t2,y1,N)
        h1=(t2-t1)/N;
        Y=zeros(length(y1),n);
        t=linspace(t1,t2,N+1);
        Y(:,1)=y1;
        for i=1:N
            k1=ODE(t(i),Y(:,i));
            k2=ODE(t(i)+h1/2,Y(:,i)+k1*h1/2);
            k3=ODE(t(i)+h1/2,Y(:,i)+k2*h1/2);
            k4=ODE(t(i)+h1,Y(:,i)+k3*h1);
            Y(:,i+1)=Y(:,i)+h1/6*(k1+2*k2+2*k3+k4);
        end
        Y=Y.';
    end

    function    [q_des,qd_des,qdd_des]=desired_trajectory(t)
        
        Amp=6;
        w1=3; w2=4; w3=5;
        phi1=0; phi2=pi/4*0; phi3=pi/2*0;
        %pi/4; phi3=pi/2;
        q_des=Amp*(sin(w1*t+phi1)*[1;0;0]+sin(w2*t+phi2)*[0;1;0]+sin(w3*t+phi3)*[0;0;1]);
        qd_des=Amp*(w1*cos(w1*t+phi1)*[1;0;0]+w2*cos(w2*t+phi2)*[0;1;0]+w3*cos(w3*t+phi3)*[0;0;1]);
        qdd_des=-Amp*(w1^2*sin(w1*t+phi1)*[1;0;0]+w2^2*sin(w2*t+phi2)*[0;1;0]+w3^2*sin(w3*t+phi3)*[0;0;1]);

         %q_des=[1;1;-1]*3;
         %qd_des=[0;0;0];
         %qdd_des=[0;0;0];
    end


    function ydot=Time_Derivative(t,y)
        
        q=y(1:n);
        qd=y(n+1:2*n);
        
        [q_des,qd_des,qdd_des]=desired_trajectory(t);
        
        [S1,X1]=RK4(@DynamicsODE_with_Christoffel_C,0,L/2-1e-10,x0,30);
        [S,X] = RK4(@DynamicsODE_with_Christoffel_C,L/2+1e-10,L,X1(end,:),30);
        x=X(end,:);
        Tend=reshape(x(1:16),4,4);      x(1:16)=[];
        J=reshape(x(1:6*n),6,n);        x(1:6*n)=[];
        Jdot=reshape(x(1:6*n),6,n);     x(1:6*n)=[];
        M=reshape(x(1:n*n),n,n);        x(1:n*n)=[];
        Mdot=reshape(x(1:n*n),n,n);     x(1:n*n)=[];
        C=reshape(x(1:n*n),n,n);    x(1:n*n)=[];
        Cc=reshape(x(1:n*n),n,n);    x(1:n*n)=[];
        Q=x(1:n).';                   x(1:n)=[];
        Aq=reshape(x(1:n*n_tendons),n,n_tendons); %x(1:n*n_tendons)=[];

        v=qd_des-Lambda*(q-q_des);
        a=qdd_des-Lambda*(qd-qd_des);
        rc=(qd-qd_des)+Lambda*(q-q_des);
                       
        if Christoffel
            tau=Aq\(M*a+Cc*v+B*qd+K*q-Kgain*rc-Q);
        else
            tau=Aq\(M*a+C*v+B*qd+K*q-Kgain*rc-Q);
        end
        %tau=[-20;10];

        qdd=M\(-(C+B)*qd-K*q+Q+Aq*tau);
%        qdd=a-M\(Cc*rc+Kgain*rc);
        ydot=[qd;qdd];
    end


clear all
close all
rad=.05; %meters
radi=.04;
L=1; % meters
Area=pi*(rad^2-radi^2);
Ixx=pi*(rad^4-radi^4)/4;
Iyy=pi*(rad^4-radi^4)/4;
Izz=pi*(rad^4-radi^4)/2;
E=.1e6; %Pa in range for silicone doi: 10.1088/1748-3190/ae6e83
nu=0.3;
G=E/(2*(1+nu)); %Pa
rho=1000; %kg/m^3
xi_star=[0;0;1;0;0;0];

global K B Md q qd f_grav Christoffel
n=size(Strain_Modes(0),2);
[r0,r_prime0]=tendon_info(0);
n_tendons=size(r0,2);

Kd=diag([Area*G,Area*G,Area*E,E*Ixx,E*Iyy,G*Izz]);
alpha=0.0;
Md=diag([Area*rho,Area*rho,Area*rho,rho*Ixx,rho*Iyy,rho*Izz]);
function Kp = Kint(s, y)
    Kp_mat = Strain_Modes(s).'*Kd*Strain_Modes(s);
    Kp = reshape(Kp_mat,n*n,1);
end
K_integrand=@(s,y) Kint(s,y);
options = odeset('RelTol',1e-12,'AbsTol',1e-14);  % tight tolerance to deal with discontinuity
[~,Karray] = ode45(K_integrand, [0,L], zeros(n*n,1), options);
% extract final stiffness matrix
K = reshape(Karray(end,:), n, n);
B=alpha*K;
a_grav=[-9.8;0;0]*0;
q=zeros(n,1);
qd=zeros(n,1);
Christoffel=0;


global x0

% Use these for the version with C
T0=eye(4);
J0=zeros(6,n);
Jdot0=zeros(6,n);
M0=zeros(n,n);
Mdot0=zeros(n,n);
C0=zeros(n,n);
Cc0=zeros(n,n);
Q0=zeros(n,1);
Aq0=zeros(n,n_tendons);

x0=[reshape(T0,16,1);
    reshape(J0,6*n,1);
    reshape(Jdot0,6*n,1);
    reshape(M0,n*n,1);
    reshape(Mdot0,n*n,1);
    reshape(C0,n*n,1);
    reshape(Cc0,n*n,1);
    Q0;reshape(Aq0,n*n_tendons,1);0;0];


q_init=zeros(n,1);
qd_init=zeros(n,1);


h=.01;

N_steps=1000;

%wn=1;
%zeta=.1;
%kp=wn^2;
%kd=2*zeta*wn;
%Kgain=eye(n)*kd
%Lambda=eye(n)*sqrt(kp/kd);

Lambda=diag([1;1;1])*15/5;
Kgain=diag([1;1;1])*.15/5;


Christoffel=0;

[t_list,Y]=ode15s(@Time_Derivative,linspace(0,N_steps*h,N_steps+1),[q_init;qd_init]);
q_list=Y(:,1:n);


PE_list=zeros(1,N_steps+1);
KE_list=zeros(1,N_steps+1);

for k=1:N_steps+1

        q=Y(k,1:n).';
        qd=Y(k,n+1:2*n).';
        
        [q_des,qd_des,qdd_des]=desired_trajectory(t_list(k));
        
        [S1,X1]=RK4(@DynamicsODE_with_Christoffel_C,0,L/2-1e-10,x0,30);
        [S,X] = RK4(@DynamicsODE_with_Christoffel_C,L/2+1e-10,L,X1(end,:),30);
        x=X(end,:);
        Tend=reshape(x(1:16),4,4);      x(1:16)=[];
        J=reshape(x(1:6*n),6,n);        x(1:6*n)=[];
        Jdot=reshape(x(1:6*n),6,n);     x(1:6*n)=[];
        M=reshape(x(1:n*n),n,n);        x(1:n*n)=[];
        Mdot=reshape(x(1:n*n),n,n);     x(1:n*n)=[];
        C=reshape(x(1:n*n),n,n);        x(1:n*n)=[];
        Cc=reshape(x(1:n*n),n,n);       x(1:n*n)=[];
        Q=x(1:n).';                   x(1:n)=[];
        Aq=reshape(x(1:n*n_tendons),n,n_tendons); %x(1:n*n_tendons)=[];

        Cdiff=Cc-C;
       %admissability=Mdot-C-C.'

        v=qd_des-Lambda*(q-q_des);
        a=qdd_des-Lambda*(qd-qd_des);
        rc_list(:,k)=(qd-qd_des)+Lambda*(q-q_des);
        q_err_list(:,k)=q-q_des;
        q_des_list(:,k)=q_des;

        RHS_list(:,k) = M*a+C*v+B*qd+K*q-Kgain*rc_list(:,k)-Q;
        tau_list(:,k)=Aq\(M*a+C*v+B*qd+K*q-Kgain*rc_list(:,k)-Q);
        %tau_list2(:,k)=Aq\(M*a+C*v+B*qd+K*q-Kgain*rc_list(:,k)-Q);
        qdd=M\(-(Cc+B)*qd-K*q+Q+Aq*tau_list(:,k));
        rcdot_list(:,k)=(qdd-qdd_des)+Lambda*(qd-qd_des);
        %residual=M*rcdot_list(:,k)+Cc*rc_list(:,k)+Kgain*rc_list(:,k)

        V_list(k)=1/2*rc_list(:,k).'*M*rc_list(:,k)+(q-q_des).'*Lambda*Kgain*(q-q_des);
        Vdot_list(k)=-(q-q_des).'*Lambda.'*K*Lambda*(q-q_des)-(qd-qd_des).'*K*(qd-qd_des);
%        Vdot_list(k)=rc_list.'*M*rcdot_list+1/2*rc_list.'*Mdot*rc_list+2*(q-q_des).'*Lambda*Kgain*;

        %tau=[-2;1];
        qdd_list(:,k)=M\(-(C+B)*qd-K*q+Q+Aq*tau_list(:,k));
        %qdd_list2(:,k)=M\(-(C+B)*qd-K*q+Q+Aq*tau_list2(:,k));
%        qdd=a-M\(C*r+Kgain*r);

        PE_list(k)=X(end,end-1);
        KE_list(k)=X(end,end);

end

RGB = orderedcolors("gem");
H = rgb2hex(RGB);

figure(1)
subplot(2,1,1)
plot(t_list,q_err_list,'LineWidth',2)
grid on
ax = gca;
ax.LineWidth = 2;         % Set axes outline width
ax.GridLineWidth = 2;     % Set major grid line width
ax.FontSize=17;
ylim([-10 10])
title('With $\mathbf{C}$','Interpreter','Latex','FontSize',17)
xlabel('$t$ (sec)','Interpreter','Latex','FontSize',17)
ylabel('$\mathbf{q}-\mathbf{q}_d$ (rad/m)','Interpreter','Latex','FontSize',17)
lgd=legend('$q_1-q_{1d}$','$q_2-q_{2d}$','$q_3-q_{3d}$');
lgd.FontSize=17;
lgd.Interpreter='Latex';

%figure
%plot(t_list,q_list,t_list,q_des_list)
%xlabel('$t$ (sec)','Interpreter','Latex')
%ylabel('q_err')
%grid on

%figure
%plot(t_list,tau_list)
%xlabel('$t$ (sec)','Interpreter','Latex','FontSize',17)
%ylabel('N','Interpreter','Latex','FontSize',17)
%lgd=legend('$q_1-q_{1d}$','$q_2-q_{2d}$','$q_3-q_{3d}$','Interperter','Latex','FontSize',17);
%ax = gca;
%ax.LineWidth = 2;         % Set axes outline width
%ax.GridLineWidth = 2;     % Set major grid line width
%lgd.FontSize=17;
%lgd.Interpreter='Latex';

figure(2)
subplot(2,1,1)
plot(t_list(2:end),diff(qdd_list,1,2)/h,'LineWidth',2);
ax = gca;
ax.LineWidth = 2;         % Set axes outline width
ax.GridLineWidth = 2;     % Set major grid line width
ax.FontSize=17;
ylim([-4 4]*1e4)
grid on
xlabel('Time')
ylabel('$\stackrel{...}{\mathbf{q}}$ (rad/m/s$^3$)','Interpreter','latex','FontSize',17)
xlabel('$t$ (sec)','Interpreter','Latex','FontSize',17)
lgd=legend(['q' char(8411) '_1'],['q' char(8411) '_2'],['q' char(8411) '_3']);
lgd.FontSize=17;
lgd.Interpreter='tex';
title('With $\mathbf{C}$','Interpreter','Latex','FontSize',17)




figure(4)
subplot(2,1,1)
plot(t_list,q_list(:,1),'Linestyle','--','Color',H(1),'LineWidth',2)
hold on
plot(t_list,q_list(:,2),'Linestyle','--','Color',H(2),'LineWidth',2)
plot(t_list,q_list(:,3),'Linestyle','--','Color',H(3),'LineWidth',2)
plot(t_list,q_des_list(1,:),'Linestyle','-','Color',H(1),'LineWidth',2)
plot(t_list,q_des_list(2,:),'Linestyle','-','Color',H(2),'LineWidth',2)
plot(t_list,q_des_list(3,:),'Linestyle','-','Color',H(3),'LineWidth',2)
title('With $\mathbf{C}$','Interpreter','Latex','FontSize',17)
xlabel('$t$ (sec)','Interpreter','Latex','FontSize',17)
ylabel('$\mathbf{q}$, $\mathbf{q}_d$  (rad/m)','Interpreter','Latex','FontSize',17)
grid on
lgd=legend('$q_1$','$q_2$','$q_3$','$q_{1d}$','$q_{2d}$','$q_{3d}$');
ax = gca;
ax.LineWidth = 2;         % Set axes outline width
ax.GridLineWidth = 2;     % Set major grid line width
ax.FontSize=17;
lgd.FontSize=17;
lgd.Interpreter='latex';


figure(5)
subplot(2,1,1)
plot(t_list,tau_list,'LineWidth',2)
title('With $\mathbf{C}$','Interpreter','Latex','FontSize',17)
grid on
xlabel('$t$ (sec)','Interpreter','Latex','FontSize',17)
ylabel('$\mathbf{\tau}$ (N)','Interpreter','Latex','FontSize',17)
ylim([-650 650])
lgd=legend('$\tau_1$','$\tau_2$','$\tau_3$','Interpreter','Latex','FontSize',17);
ax = gca;
ax.LineWidth = 2;         % Set axes outline width
ax.GridLineWidth = 2;     % Set major grid line width
ax.FontSize=17;
lgd.FontSize=17;
lgd.Interpreter='Latex';



figure(3)
%figure
%plot(t_list,V_list,t_list,Vdot_list)
%xlabel('Time')
%ylabel('V')

%figure
%plot(t_list,KE_list,t_list,PE_list,t_list,KE_list+PE_list)
%xlabel('Time')
%ylabel('Energy')
%legend('Kinetic','Potential','Total')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Christoffel=1;

[t_list,Y]=ode15s(@Time_Derivative,linspace(0,N_steps*h,N_steps+1),[q_init;qd_init]);
q_list=Y(:,1:n);


PE_list=zeros(1,N_steps+1);
KE_list=zeros(1,N_steps+1);

for k=1:N_steps+1

        q=Y(k,1:n).';
        qd=Y(k,n+1:2*n).';
        
        [q_des,qd_des,qdd_des]=desired_trajectory(t_list(k));
        
        [S1,X1]=RK4(@DynamicsODE_with_Christoffel_C,0,L/2-1e-10,x0,30);
        [S,X] = RK4(@DynamicsODE_with_Christoffel_C,L/2+1e-10,L,X1(end,:),30);
        x=X(end,:);
        Tend=reshape(x(1:16),4,4);
        x(1:16)=[];
        J=reshape(x(1:6*n),6,n);        
        x(1:6*n)=[];
        Jdot=reshape(x(1:6*n),6,n);     x(1:6*n)=[];
        M=reshape(x(1:n*n),n,n);        
        x(1:n*n)=[];
        Mdot=reshape(x(1:n*n),n,n);     x(1:n*n)=[];
        C=reshape(x(1:n*n),n,n);        x(1:n*n)=[];
        Cc=reshape(x(1:n*n),n,n);       
        x(1:n*n)=[];
        Q=x(1:n).';                   
        x(1:n)=[];
        Aq=reshape(x(1:n*n_tendons),n,n_tendons); %x(1:n*n_tendons)=[];

        Cdiff=Cc-C;
       %admissability=Mdot-C-C.'

        v=qd_des-Lambda*(q-q_des);
        a=qdd_des-Lambda*(qd-qd_des);
        rc_list(:,k)=(qd-qd_des)+Lambda*(q-q_des);
        q_err_list(:,k)=q-q_des;
        q_des_list(:,k)=q_des;

        tau_list(:,k)=Aq\(M*a+Cc*v+B*qd+K*q-Kgain*rc_list(:,k)-Q);
        %tau_list2(:,k)=Aq\(M*a+C*v+B*qd+K*q-Kgain*rc_list(:,k)-Q);
        qdd=M\(-(Cc+B)*qd-K*q+Q+Aq*tau_list(:,k));
        rcdot_list(:,k)=(qdd-qdd_des)+Lambda*(qd-qd_des);
        %residual=M*rcdot_list(:,k)+Cc*rc_list(:,k)+Kgain*rc_list(:,k)

        V_list(k)=1/2*rc_list(:,k).'*M*rc_list(:,k)+(q-q_des).'*Lambda*Kgain*(q-q_des);
        Vdot_list(k)=-(q-q_des).'*Lambda.'*K*Lambda*(q-q_des)-(qd-qd_des).'*K*(qd-qd_des);
%        Vdot_list(k)=rc_list.'*M*rcdot_list+1/2*rc_list.'*Mdot*rc_list+2*(q-q_des).'*Lambda*Kgain*;

        %tau=[-2;1];
        qdd_list(:,k)=M\(-(C+B)*qd-K*q+Q+Aq*tau_list(:,k));
        %qdd_list2(:,k)=M\(-(C+B)*qd-K*q+Q+Aq*tau_list2(:,k));
%        qdd=a-M\(C*r+Kgain*r);

        PE_list(k)=X(end,end-1);
        KE_list(k)=X(end,end);

        p=X(:,13:15);
        %if mod(k,5)==0 && k<50
            figure(3)
        plot3(p(:,1),p(:,2),p(:,3),'b');
        grid on
        view([1 2 .5])
        xlim([-1 1])
        ylim([-1 1])
        zlim([-1 1])
        hold off
        daspect([1 1 1])
        drawnow
        %end
end

figure(1)
subplot(2,1,2)
plot(t_list,q_err_list,'LineWidth',2)
grid on
ax = gca;
ax.LineWidth = 2;         % Set axes outline width
ax.GridLineWidth = 2;     % Set major grid line width
ax.FontSize=17;
ylim([-10 10])
title('With $\mathbf{C}^*$','Interpreter','Latex','FontSize',17)
xlabel('$t$ (sec)','Interpreter','Latex','FontSize',17)
ylabel('$\mathbf{q}-\mathbf{q}_d$ (rad/m)','Interpreter','Latex','FontSize',17)
lgd=legend('$q_1-q_{1d}$','$q_2-q_{2d}$','$q_3-q_{3d}$');
lgd.FontSize=17;
lgd.Interpreter='Latex';


figure(4)
subplot(2,1,2)
plot(t_list,q_list(:,1),'Linestyle','--','Color',H(1),'LineWidth',2)
hold on
plot(t_list,q_list(:,2),'Linestyle','--','Color',H(2),'LineWidth',2)
plot(t_list,q_list(:,3),'Linestyle','--','Color',H(3),'LineWidth',2)
plot(t_list,q_des_list(1,:),'Linestyle','-','Color',H(1),'LineWidth',2)
plot(t_list,q_des_list(2,:),'Linestyle','-','Color',H(2),'LineWidth',2)
plot(t_list,q_des_list(3,:),'Linestyle','-','Color',H(3),'LineWidth',2)
title('With $\mathbf{C}^*$','Interpreter','Latex','FontSize',17)
xlabel('$t$ (sec)','Interpreter','Latex','FontSize',17)
ylabel('$\mathbf{q}$, $\mathbf{q}_d$  (rad/m)','Interpreter','Latex','FontSize',17)
grid on
lgd=legend('$q_1$','$q_2$','$q_3$','$q_{1d}$','$q_{2d}$','$q_{3d}$');
ax = gca;
ax.LineWidth = 2;         % Set axes outline width
ax.GridLineWidth = 2;     % Set major grid line width
ax.FontSize=17;
lgd.FontSize=17;
lgd.Interpreter='Latex';



figure(5)
subplot(2,1,2)
plot(t_list,tau_list,'LineWidth',2)
title('With $\mathbf{C}^*$','Interpreter','Latex','FontSize',17)
grid on
xlabel('$t$ (sec)','Interpreter','Latex','FontSize',17)
ylabel('$\mathbf{\tau}$ (N)','Interpreter','Latex','FontSize',17)
ylim([-650 650])
lgd=legend('$\tau_1$','$\tau_2$','$\tau_3$','Interpreter','Latex','FontSize',17);
ax = gca;
ax.LineWidth = 2;         % Set axes outline width
ax.GridLineWidth = 2;     % Set major grid line width
ax.FontSize=17;
lgd.FontSize=17;
lgd.Interpreter='Latex';

figure(2)
subplot(2,1,2)
plot(t_list(2:end),diff(qdd_list,1,2)/h,'LineWidth',2);
ax = gca;
ax.LineWidth = 2;         % Set axes outline width
ax.GridLineWidth = 2;     % Set major grid line width
ax.FontSize=17;
ylim([-4 4]*1e4)
grid on
xlabel('Time')
ylabel('$\stackrel{...}{\mathbf{q}}$ (rad/m/s$^3$)','Interpreter','latex','FontSize',17)
xlabel('$t$ (sec)','Interpreter','Latex','FontSize',17)
lgd=legend(['q' char(8411) '_1'],['q' char(8411) '_2'],['q' char(8411) '_3']);
lgd.FontSize=17;
lgd.Interpreter='tex';
title('With $\mathbf{C}^*$','Interpreter','Latex','FontSize',17)




end
%% Math 714 Final Project -- Glaciology Group 

% Four teammates each have one equation 
%   1. alex --- velocity equation, Picard + centered FD
%   2. jaela ---  ice mass conservation, Forward Euler
%   3. kit ---  till void ratio, Forward Euler
%   4. carson --- bed relaxation, implicit Euler
clear; close all; clc;



%% shared paramters and spatial grid 
sec_per_year = 365.25*24*3600;
rho_i = 910;                  % ice density [kg/m^3]
rho_a = 3300;                 % asthenosphere density [kg/m^3]
L = 317000;         % domain length [m] %  set to match Hinitial
dx = 100;                     % cell width [m]
m = round(L/dx);
x_center = ((0:m-1)' + 0.5)*dx;
x_face = (0:m)'*dx;
% Velocity and ice mass balance parameters
A = 3e-24;                    % Glen flow-law rate factor [Pa^-3 s^-1]
mu = 0.5;                     % dimensionless basal friction coefficient
%I had to change Jaelas code here to correct for conservation of mass 
a0 = 0.1/sec_per_year;
adot = a0*(1 - 2*x_center/L);
u0 = 1/sec_per_year;  % 1 m/yr [m/s]
% Till void-ratio parameters (from Kit)
rho_w = 1000;     % water density [kg/m^3]
latent_heat = 330000;         % latent heat [J/kg]
h_s = 1;                      % active till thickness [m]
q_geo = 0.065;          % geothermal heat flux [W/m^2]
k_thermal = 2;          % thermal conductivity [W/(m K)]
delta_T = -20;                % temperature difference [K]
C_e = 0.0345;           % compressibility coefficient
e_ref = 0.78;       % reference void ratio
N_ref = 1000;                 % reference effective pressure [Pa]
% Bed parameters (carson Gia)
tau_seconds = 3000*sec_per_year; 

%% shared time grid
end_time = 5*sec_per_year;  % [s]
req_dt = 1*24*3600;  % [s]
nt = ceil(end_time/req_dt);
dt = end_time/nt;
time_years = (0:nt)*dt/sec_per_year;
%% IC 
%H = 100*ones(m,1);       % initial ice thickness [m]
H = max(2000 - 0.006*x_center, 100); % IC from Haseloff et al 2025
b_reference = -0.02*x_center; % bed with no isostatic deflection [m]
w = zeros(m,1);   % bed depression,[m] remark ---- positive is down
N_initial = 2e6*ones(m,1);    % [Pa]
e = e_ref - C_e*log(N_initial/N_ref);
% Save solution in columns indexed by time
H_history = zeros(m,nt+1);
e_history = zeros(m,nt+1);
N_history = zeros(m,nt+1);
w_history = zeros(m,nt+1);
u_history = zeros(m+1,nt+1);
mass_error = zeros(nt,1); % conservation  [m^2]
H_history(:,1) = H;
e_history(:,1) = e;
N_history(:,1) = N_initial;
w_history(:,1) = w;
%%+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
%% TIME LOOP!!!!!!!!!!! this is where we couple all four equations 
u_guess = [0; x_center]/sec_per_year; %zeros(m+1,1);
u_center = u_guess; %0.5*(u_guess(1:end-1)+u_guess(2:end));
picard_iterations = zeros(nt+1,1);
picard_residual = zeros(nt+1,1);
fig2 = figure(2);
set(gcf, 'Units', 'pixels', 'Position', [100 100 584 356],'Resize','off');
% Create and open the video object
vidObj = VideoWriter('icesheet5yr_break');
open(vidObj);

for it = 1:nt
    % coupling a Void ratio e -> effective pressure N [Pa]
    N = effective_pressure_from_e(e, N_ref, e_ref, C_e);
    % coupling b Ice thickness H and bed depression w -> bed b [m]
    b = b_reference - w;   % w>0 means the bed moves downward
    % Alex part: 
    [u_face,~,picard_iterations(it),picard_residual(it)] = alex_staggered_u(x_face,H,N,b,A,mu,u_guess);
    u_guess = u_face;
    u_history(:,it) = u_face;
    % coupling c: Convert face velocity to cell-center velocity for till
    u_center = 0.5*(u_face(1:end-1)+u_face(2:end)); 
    
    % carson's gia: 
    w_new = bed_implicit_step(w,H,dt,tau_seconds,rho_i,rho_a);
    
    % Kit's part:
    dedt = void_ratio_rhs(H,u_center,e,mu,u0, N_ref,e_ref,C_e,h_s,rho_w,latent_heat,q_geo,k_thermal,delta_T);
    e_new = e + dt*dedt;      % Kit's Forward Euler option
 
    % Jaela part: 
    [dHdt, flux] = mass_balance_rhs(H,u_face,adot,dx);
    H_new = max(H + dt*dHdt, 0);  
    % look at descrete mass bal before overriding H
    actual_change = dx*sum(H_new-H);
    predicted_change = dt*(dx*sum(adot)-(flux(end)-flux(1)));
    mass_error(it) = actual_change-predicted_change;
    % need all three evolving variables move tg to time t_(n+1)
    H = H_new;
    e = e_new;
    w = w_new;
    H_history(:,it+1) = H;
    e_history(:,it+1) = e;
    N_history(:,it+1) = effective_pressure_from_e(e,N_ref,e_ref,C_e);
    w_history(:,it+1) = w;
    
    if mod(it,floor(nt/100))==0
        yyaxis left
        %hold on
        plot(x_center,H,':','LineWidth',4); hold off
        set(gca, 'FontSize', 15, 'Layer', 'top')
        ylabel("Ice Thickness (m)")
        %axis([0 10000 99.95 100.1])
        yyaxis right
        u_myr = u_center*sec_per_year;
        plot(x_center,u_myr,'LineWidth',4); hold off
        ylabel("Velocity (m/yr)")
        %plot(x_center,-w) %w>0 means bed moves down
        %axis([0 10000 0 6e-6])
        xlabel('x (m)')
        title("Time in years:", it*dt/sec_per_year)
        legend({'Ice Thickness','Velocity'}, 'Location','best')
        drawnow
        % Get the current frame
        currFrame = getframe(fig2);
        % Write the current frame
        writeVideo(vidObj,currFrame);
        pause(0.01)
    end
end
% Close (and save) the video object
close(vidObj);

% final u is from final N H b
N = effective_pressure_from_e(e,N_ref,e_ref,C_e);
b = b_reference-w;
[u_final,~,picard_iterations(end),picard_residual(end)] = alex_staggered_u(x_face,H,N,b,A,mu,u_guess);
u_history(:,end) = u_final;


%% Plots
figure('Color','w','Name','MATH 714: Four coupled equations',...
    'Renderer', 'painters', 'Position',[10 10 1000 700]);
subplot(2,3,1);
plot(x_center,H_history(:,1),'k--',x_center,H_history(:,end),'b-','LineWidth',1.5, 'LineWidth',4);
xlabel('x (m)'); ylabel('H (m)'); title('Ice thickness');
legend('Initial','Final','Location','best'); grid on;
set(gca, 'FontSize', 15, 'Layer', 'top')
subplot(2,3,2);
plot(x_face,u_history(:,1)*sec_per_year,'k--', x_face,u_history(:,end) *sec_per_year,'b-','LineWidth',4);
xlabel('x (m)'); ylabel('u (m/year)'); title('Ice velocity');
legend('Initial','Final','Location','best'); grid on;
set(gca, 'FontSize', 15, 'Layer', 'top')
subplot(2,3,3);
plot(x_center,N_history(:,1)/1e6,'k--', x_center,N_history(:,end)/1e6,'b-','LineWidth',4);
xlabel('x (m)'); ylabel('N (MPa)'); title('Effective pressure');
legend('Initial','Final','Location','best'); grid on;
set(gca, 'FontSize', 15, 'Layer', 'top')
subplot(2,3,4);
plot(x_center,e_history(:,1),'k--', x_center,e_history(:,end),'b-','LineWidth',4);
xlabel('x (m)'); ylabel('e'); title('Till void ratio');
legend('Initial','Final','Location','best'); grid on;
set(gca, 'FontSize', 15, 'Layer', 'top')
subplot(2,3,5);
plot(x_center,1000*w_history(:,1),'k--', x_center,1000*w_history(:,end),'b-','LineWidth',4);
xlabel('x (m)'); ylabel('w (mm, downward)'); title('Bed depression');
legend('Initial','Final','Location','best'); grid on;
set(gca, 'FontSize', 15, 'Layer', 'top')
subplot(2,3,6);
plot(time_years,mean(N_history,1)/1e6,'LineWidth',4);
xlabel('Time (years)'); ylabel('Mean N (MPa)');
title('Pressure feedback over time'); grid on;
set(gca, 'FontSize', 15, 'Layer', 'top')



%% Jacobian Eigenvalue Analysis
% Calculate Jacobian at the final time step
J = coupled_jacobian(H_history(:,end), e_history(:,end),w_history(:,end), u_history(:,end),b_reference,dx,A,mu,u0, N_ref,e_ref,C_e,h_s,rho_w,latent_heat, k_thermal,delta_T,rho_i,rho_a,tau_seconds);
% Calculate eigenvalues in inverse years
lambda = eig(J)*sec_per_year;
% Print largest real eigenvalue
fprintf('Max real eigenvalue: %.8g\n',max(real(lambda)));
% Plot eigenvalues in the complex plane
figure(3);
plot(real(lambda),imag(lambda),'b.','MarkerSize',12)
hold on
set(gca, 'FontSize', 15, 'Layer', 'top')
xline(0,'r--')
xlabel('Real Part (1/year)')
ylabel('Imaginary Part (1/year)')
title('Jacobian Eigenvalues')
grid on


%% Error Analysis
%manufactured solution values 
dx_list = [400 200 100 50 25];
F_exact = @(x) a0*(x - x.^2/L);
Hex = @(x) 2000 - 1000*(x/L).^2;
err = zeros(size(dx_list));
for k = 1:numel(dx_list)
    dx_t = dx_list(k);
    m_t = round(L/dx_t);
    xc = ((0:m_t-1)' + 0.5)*dx_t;
    xf = (0:m_t)'*dx_t;
    F_exact = @(xf) a0*(xf - xf.^2/L);
    H_c = Hex(xc);
    uex = F_exact(xf)./Hex(xf);
    adot_ex = a0*(1 - 2*xc/L);
    [dHdt, flux_nu] = mass_balance_rhs(H_c,uex,adot_ex,dx_t);
    err(k) = max(abs(flux_nu - F_exact(xf)));
end
p = polyfit(log(dx_list),log(err),1);
   fprintf('Flux error slope = %.2f\n', p(1));

figure(5);
loglog(dx_list,err, 'bo-','LineWidth',4); hold on
loglog(dx_list, err(1)*(dx_list/dx_list(1)).^2, 'r--', 'LineWidth', 4) 
hold off
xlabel('\Delta x (m)')
ylabel('Error (m^2/s)')
xticks([25 50 100 200 400])
set(gca, 'XDir', 'reverse')
grid on;
title('Spatial Convergence Analysis of Mass Balance Flux')
legend('Numerical error', 'O(\Delta x^2) reference', 'Location', 'northwest')
set(gca, 'FontSize', 15, 'Layer', 'top')

%% LOCAL FUNCTIONS++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


%% Kit Function 
function N = effective_pressure_from_e(e,N_ref,e_ref,C_e)
N = N_ref.*exp((e_ref-e)./C_e);
end

%% Jaela Function
function [dHdt,F] = mass_balance_rhs(H,u_face,adot,dx)
H_face = [H(1); (H(1:end-1)+H(2:end))/2; 0];
F = u_face.*H_face;
dHdt = adot-diff(F)/dx;
end

%% Kit Function 2
function dedt = void_ratio_rhs(H,u,e,mu,u0, ...
    N_ref,e_ref,C_e,h_s,rho_w,Lh,q_geo,k_thermal,delta_T)
N = effective_pressure_from_e(e,N_ref,e_ref,C_e);
tau_b = mu.*N.*u./sqrt(u.^2+u0.^2);          % basal stress [Pa]
frictional_heating = tau_b.*u;               % [W/m^2]
dedt = (frictional_heating+q_geo-k_thermal*delta_T./H) ...
       ./(h_s*rho_w*Lh);                      % [1/s]
end

%% Carson Function 
function w_next = bed_implicit_step(w,H,dt,tau_seconds,rho_i,rho_a)
w_inf = (rho_i/rho_a).*H;
r = dt/tau_seconds;
w_next = (w+r.*w_inf)./(1+r);
end

%% Alex Function 
function [u_face,H_face,k,relres] = alex_staggered_u(x_face,H,N,b,A,mu,u_guess)
n = 3; rho = 910; g = 9.81;
u_0 = 1/(365.25*24*3600); eps_0 = 1e-12;
m = length(H); dx = x_face(2)-x_face(1);
H_face = [H(1); (H(1:end-1)+H(2:end))/2; 0];
s = H+b;
N_face = (N(1:end-1)+N(2:end))/2;
rhs = -rho*g*H_face(2:end-1).*diff(s)/dx;
u_face = u_guess(:);
u_face([1,end]) = 0;
for k = 1:2000
    K = 2*A^(-1/n).*H.*((diff(u_face)/dx).^2+eps_0^2).^((1/n-1)/2);
    left = K(1:end-1)/dx^2;
    right = K(2:end)/dx^2;
    C = mu*N_face./sqrt(u_face(2:end-1).^2+u_0^2);
    M = sparse(1:m-1,1:m-1,left+right+C,m-1,m-1);
    M = M + sparse(1:m-2,2:m-1,-right(1:end-1),m-1,m-1);
    M = M + sparse(2:m-1,1:m-2,-left(2:end),m-1,m-1);
    u_trial = [0; M\rhs; 0];
    u_new = 0.5*u_face+0.5*u_trial;
    change = norm(u_new-u_face,inf)/max(norm(u_new,inf),u_0);
    u_face = u_new;
    ux = diff(u_face)/dx;
    K = 2*A^(-1/n).*H.*(ux.^2+eps_0^2).^((1/n-1)/2);
    drag = mu*N_face.*u_face(2:end-1)./sqrt(u_face(2:end-1).^2+u_0^2);
    residual = -diff(K.*ux)/dx+drag-rhs;
    relres = norm(residual,inf)/max(norm(rhs,inf),1);
    if change < 1e-6 && relres < 1e-6
        return
    end
end
error('Picard failed -- rel momentum res %.3e, iterate change %.3e.',relres,change);
end

%% plotting Function --- i got this from Ai i need to actually figure this out i hate plotting 
function [xs,ys,zs] = glacier_wall(X,Y,B,S,side)
% Two horizontal edges joined vertically to form one translucent wall.
B = B(:).'; S = S(:).';
if side <= 2
    row = 1; if side == 2, row = size(X,1); end
    xs = repmat(X(row,:),2,1); ys = repmat(Y(row,:),2,1);
    zs = [B;S];
else
    col = 1; if side == 4, col = size(X,2); end
    xs = repmat(X(:,col).',2,1); ys = repmat(Y(:,col).',2,1);
    zs = [repmat(B(col),1,size(X,1));repmat(S(col),1,size(X,1))];
end
end

function J = coupled_jacobian(H,e,w,u,b_reference, ...
    dx,A,mu,u0,N_ref,e_ref,C_e,hs,rhow,Lh, ...
    kt,dT,rhoi,rhoa,tau)

m = numel(H);
I = speye(m);
Z = sparse(m,m);

% Staggered grid operators
E = speye(m+1);
E = E(:,2:end-1);

D = (E(2:end,:)-E(1:end-1,:))/dx;

P = sparse(1:m-1,1:m-1,0.5,m-1,m) ...
    + sparse(1:m-1,2:m,0.5,m-1,m);

Q = P';

% Current effective pressure and velocity
N = N_ref*exp((e_ref-e)/C_e);
Nf = P*N;
Hf = P*H;

ui = u(2:end-1);
ux = diff(u)/dx;
uc = Q*ui;

% Constants
eps0 = 1e-12;
g = 9.81;
n = 3;

sx = -D'*(H+b_reference-w);

a = 2*A^(-1/n);
z = ux.^2+eps0^2;

diagv = @(v) spdiags(v,0,numel(v),numel(v));

% Linearization of longitudinal stress
stressH = a*z.^((1/n-1)/2).*ux;

stressU = a*H.*z.^((1/n-1)/2) ...
    .*(1+(1/n-1)*ux.^2./z);

% Linearization of basal friction
fric = ui./sqrt(ui.^2+u0^2);

Ru = D'*diagv(stressU)*D ...
    + diagv(mu*Nf.*u0^2./(ui.^2+u0^2).^(3/2));

RH = D'*diagv(stressH) ...
    + rhoi*g*(diagv(sx)*P-diagv(Hf)*D');

Re = -diagv(mu*fric)*P*diagv(N/C_e);

Rw = rhoi*g*diagv(Hf)*D';

% Velocity sensitivity to H, e and w
U = -(Ru\[RH,Re,Rw]);

% Mass balance Jacobian
JH = -D*(diagv(Hf)*U ...
    + [diagv(ui)*P,Z(1:m-1,:),Z(1:m-1,:)]);

% Void ratio Jacobian
den = hs*rhow*Lh;

heat = uc.^2./sqrt(uc.^2+u0^2);

dheat = uc.*(uc.^2+2*u0^2) ...
    ./(uc.^2+u0^2).^(3/2);

Je = (diagv(mu*N.*dheat)*Q*U ...
    + [diagv(kt*dT./H.^2), ...
    diagv(-mu*N.*heat/C_e),Z])/den;

% Bed adjustment Jacobian
Jw = [(rhoi/rhoa)/tau*I,Z,-I/tau];

% Assemble and scale the full Jacobian
S = diagv([100*ones(m,1); ...
    ones(m,1); ...
    100*ones(m,1)]);

J = full(S\([JH;Je;Jw]*S));

end
%% Mass Balance Equation, Final Math 714 Project
%elliptic mass balance equation, dH/dt + d(uH)/dx = adot 
% step 1: get solved u from Alex 
% step 2: solve for H (foward Euler)

%% Define variables

denw  = 1000;      % kg/m3, density of water
Lh    = 330000;    % J/kg, latent heat
h0    = 1;         % m, drained hydraulically active sediment thickness
qgeo  = 0.065;     % W/m2, geothermal heat flux
Tmelt = 273;       % K
Tsurf = -20 + Tmelt;
delT  = -20;       % K, difference between surface and melt
mu    = 0.5;       % sliding param
k     = 2;         % W/mK, thermal conductivity
Ce    = 0.0345;    % coeff of compressibility
rho_i = 910;       % kg/m^3, density of ice
rho_a = 3300;      % kg/m^3, density of asthenosphere
tau   = 3000;      % time constant

er = 0.78;         % void reference parameter
Nr = 1000;         % Pa, reference value for effective pressure

dx = 1;
x  = 0:dx:1000;    % inclusive of 1000, like np.arange(0, 1000+dx, dx)
disp(numel(x))

Hi = max(2000 - 0.006*x, 100);   % m, from Haseloff 2025
ui = 1*x;
Ni = 20.85 - 1e-6*x;             % MPa

hsi = h0;
u0  = 1;                         % m/yr, for calculating taub
taub = mu*Ni.*ui ./ sqrt(ui.^2 + u0^2);   % basal shear resistance

Nfrome = @(ei) Nr .* exp((er - ei) ./ Ce);

efromN = @(Ni) er - Ce .* log(Ni ./ Nr);

% Kit's function to solve
dedt = @(Hi, ui, ei) (1 ./ (hsi*denw*Lh)) .* ...
    ( (Nfrome(ei) .* mu .* ui ./ sqrt(ui.^2 + u0^2)) .* ui ...
    + qgeo - k*delT ./ Hi );

dt      = 0.01;
tottime = 100;
time    = 0:(tottime/dt - 1);  

 
%Parameters
sec_per_year = 24*3600*365; 
adot = 0.1/sec_per_year; % accumulation in %meters per second 
A = 3e-24;  % Pa^-3 s^-1
mu = 0.5;   % dimensionless


% Set up for grid and computation    

% x
L = 10000;                          % m
dx = 100;                           % m
m = L/dx;
x_center = (dx/2:dx:L-dx/2)';       % m
x_face = (0:dx:L)';                 % m
% x_l  = 0;           % this is the left end of domain [m]
% x_r = 10000;        % same  but right end [m]
N = 2e6*ones(m,1); 
% num_space_grid = 101;         % number of spatial grid poiN_ts
% x  = linspace(x_l, x_r, num_space_grid)';   % Column vector, size num_space_grid x 1
b = -0.02*x_center;   

%t 
t_i = 0;  % Initial time [s]
t_f = 24 * 3600; % end time [s]
dt  = 3600;   % time step [s]
N_t = round((t_f-t_i)/dt) + 1;
t = t_i + (0:N_t-1)*dt;


% Initial thickness
H = zeros(m,N_t); 
H(:,1) = 100; %initialize with some constant 

% Forward euler (time looP) 
for n  = 1:N_t-1
    [u_face,~] = alex_staggered_u(x_face,H(:,n),N,b,A,mu);
    f = F_solver(H(:,n), u_face, adot, dx);
    H(:,n+1) = max(H(:,n) + dt*f, 0); %makes sure that these are non-negative
end


%% Plotting 
figure(1);
plot(x_face,u_face*sec_per_year, 'LineWidth',2)

%% Local Functions 

% f function 
function dFdt = F_solver(H, u_face, adot, dx)
%centered finite difference 
H_face = [H(1); (H(1:end-1) + H(2:end))/2; 0]; %add the different H's elementwise and then divide by two to interpolate between the different H's to match with u grid (add each neighboring pair) 
F = u_face .* H_face; %flux product
dFdt = adot - diff(F)/dx; %use diff to take the derivative of the product F 
end


%--------------------------------------------------------------------------%


% u function 
function [u_face,H_face] = alex_staggered_u(x_face,H,N,b,A,mu)
% Constants
n = 3;
rho = 910;
g = 9.81;
u_0 = 1/(365.25*24*3600);  
eps_0 = 1e-12;% Strain-rate regularization [1/s]
%staggered grid!!!!!!!!!!!!!!!!!!!!
x_face = x_face(:);
H = H(:); N = N(:); b = b(:);
m = length(H);
dx = x_face(2)-x_face(1);
% Ice thickness @ velocity faces 
H_face = [H(1); (H(1:end-1)+H(2:end))/2; 0];
% Surface elevation @ cell centers
s = H+b;
% Initial face velocities
u_face = zeros(m+1,1);
for k = 1:400
    % longitudinal coefficient at cell centers; remark -- this uses old u
    u_x_center = diff(u_face)/dx;
    K = 2*A^(-1/n).*H.*(u_x_center.^2+eps_0^2).^((1/n-1)/2);
    % basal drag coefficient at ~~interior~~ velocity faces
    N_face = (N(1:end-1)+N(2:end))/2;
    C = mu.*N_face./sqrt(u_face(2:end-1).^2+u_0^2);
    % new face velocity linear system
    M = sparse(m+1,m+1);
    rhs = zeros(m+1,1);
    M(1,1) = 1;           % u(0)=0
    M(end,end) = 1;       % u(xL)=0
    % Face j is between centers j-1 and j     also j=2,...,m
    for j=2:m
        left=K(j-1)/dx^2;
        right=K(j)/dx^2;
        M(j,j-1) = -left;
        M(j,j)=left+right+C(j-1);
        M(j,j+1) = -right;
        rhs(j)=-rho*g*H_face(j)*(s(j)-s(j-1))/dx;
    end
    u_trial = M\rhs;
    u_new = 0.5*u_face + 0.5*u_trial; %relaxation
    if norm(u_new-u_face,inf) < 1e-6*max(norm(u_new,inf),u_0)
        u_face = u_new;
        return
    end
    u_face = u_new;
end
warning('picard not converging in these number of iterations.');
end





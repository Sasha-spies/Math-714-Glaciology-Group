%% 714 Final Project Constants & Params 

%% Constants 
% ========================================================
%% shared const
seconds_per_year = 365.25*24*60*60;  % s
rho_i = 917;                         % kg/m^3, ice density
rho_a = 3300                         % kg/m^3, asthenosphere density
rho_w = 1000;                        % kg/m^3
g = 9.81;                            % m/s^2
mu = 0.5;                            % dimensionless
u_0 = 1/seconds_per_year;            % m/s

%  Eq 1 --- ice thickness mass bal
beta = 0.007/seconds_per_year;      % 1/s
ELA = 1300;                         % m
z_0 = 1600;                         % m
alpha = 0.05;                       % dimensionless
H_initial_max = 1000;               % m 
H_initial_min = 0;                  % m 

%  Eq 2 --- Ice velocity stress balance
A = 3e-24;                          % Pa^-3 s^-1
n = 3;                              % dimensionless
eps_0 = 1e-12;                      % 1/s
u_left = 0;                         % m/s
u_right = 0;                        % m/s
picard_maxiter = 400;               % dimensionless
picard_omega = 0.5;                 % dimensionless
picard_tol = 1e-6;                  % dimensionless

% Eq 3 --- Till Water balance 
L_h = 330000;                       % J/kg
h_s0 = 1;                           % m
q_geo = 0.065;                      % W/m^2
T_melt = 273.15;                    % K
T_surface = 253.15;                 % K
delta_T = T_surface - T_melt;       % K
k_thermal = 2;                      % W/(m K)
C_e = 0.0345;                       % dimensionless
e_r = 0.78;                         % dimensionless
N_r = 1000;                         % Pa
N_initial = 2e6;                    % Pa 
e_initial = e_r - C_e*log(N_initial/N_r);
H_thermal_floor = 1;                % m 

% Eq 4 --- GIA 
% Carson can add these ihdk 
eta = ;                         % Pa s
rho_r = ;                       % kg/m^3
E_lith = ;                      % Pa
nu_lith = ;                     % dimensionless
T_e = ;                         % m
D = E_lith*T_e^3/(12*(1-nu_lith^2)); % N m
delta_b_initial = 0;            % m 

%% Params 
% ==========================================================
L = 20000;                          % m
dx = 100;                           % m
num_cells = round(L/dx);            % dimensionless
dt = 86400;                         % s 
t_final = 200*seconds_per_year;     % s 
num_steps = ceil(t_final/dt);       % dimensionless

%  GRID
% ==========================================================
x_center = (dx/2:dx:L-dx/2)';      % m
x_face = (0:dx:L)';                % m

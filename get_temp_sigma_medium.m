function [T_med, T_particle, sigma_medium, distance, time] = get_temp_sigma_medium(x,sigma_abs,lambda_x,string)
R = x;           % NP radii m
V = (4/3)*pi*R^3;    % volume m^3
A_surf = 4*pi*R^2;   % area m^2

% PMMA prop
rho_s = 1180;        % density kg/m^3
c_s = 1500;          % specific heat capacity J/(kg K)
C_s = rho_s * c_s * V; % bead heat capacity J/K

if string=="nujol"
    rho_l = 870;         % density kg/m^3
    c_l = 2000;          % specific heat capacity J/(kg K)
    k_l = 0.1243;          % heat conductivity W/(m^2 K)
    c_v = 1.7692e6;       % volumetric heat capacity J/(m^3 K) (measured)
    alpha_l = k_l / (c_v); % Thermal diffusivity  m^2/s (measured)
    n_med=1.477;          % ref index
    dn_dT=-4e-4;          %thermooptic coef
else %air
    rho_l = 1.184;        
    c_l = 1005;
    c_v=rho_l*c_l;
    k_l = 0.026;          
    alpha_l = k_l / (rho_l * c_l); 
    n_med=1;
    dn_dT=-1e-6;
end

% Heat exchange
Nu = 2;
d = 2*R;             
h = Nu * k_l / d; 

% Room temperature
T0 = 300;

% IR laser intensity and absorption cross-sectrion
I = 4.4840e9;
sigma = sigma_abs;  

% absorbed power
P_abs = I * sigma;   % W

pulse_duration = 30e-9; 

% space grid
r_max = 10e-6;         % max radii
dr = 1e-9;            % step
r = R:dr:r_max;
N = length(r);

% time grid
dt = 1e-10;            % step
t_max = 130e-9;         % maximal time
time = 0:dt:t_max;
Nt = length(time);

% Initial conditions
T_s = zeros(1,Nt);
T_s(1) = T0;          % sphere temp

T_l = T0 * ones(N,Nt); % med temp

% Source function
Q_heat = zeros(1,Nt);
Q_heat(time <= pulse_duration) = P_abs;

lambda = alpha_l * dt / dr^2;

% Scheme
a_diag = zeros(N,1);
b_diag = zeros(N,1);
c_diag = zeros(N,1);
d_vec = zeros(N,1);

a_diag = -lambda * (1 - dr./r');
b_diag = 1 + 2*lambda*r'./r';
c_diag = -lambda * (1 + dr./r');

beta = h * dr / k_l;

% Boundary condition at R
b_diag(1) = 1 + beta;
c_diag(1) = -1;
a_diag(1)=0;

% Boundary condition at r=r_max
b_diag(N) = 1;  
a_diag(N) = 0;
c_diag(N) = 0;

T_old = T_l(:,1);

for n = 1:Nt-1
    d_vec = T_old;
    d_vec(1) = beta * T_s(n);
    d_vec(N) = T0;
    
    %solve for medium temperature
    T_new = thomas_algorithm(a_diag, b_diag, c_diag, d_vec);
    
    T_l(:, n+1) = T_new;
    
    % solve for NP temperature with prediction-correction
    dT_s = dt / C_s * (Q_heat(n) - h * A_surf * (T_s(n) - T_l(1,n)));
    T_s_new = T_s(n) + dT_s;
    dT_s_new=dt / C_s * (Q_heat(n+1) - h * A_surf * (T_s_new - T_l(1,n+1)));
    dT_s=(dT_s+dT_s_new)/2;
    T_s(n+1)=T_s(n)+dT_s;
    
    T_old = T_new;
    
    %check energy balance
    energy_input = sum(Q_heat(1:(n-1))) * dt;
    energy_particle = C_s * (T_s(n) - T0);
    energy_medium = trapz(r, 4*pi*r'.^2 * c_v .* (T_l(:,(n)) - T0));
if  100*abs(energy_input - (energy_particle + energy_medium))/energy_input>5 || n==(Nt-1)
    fprintf('Energy balance:\n');
    fprintf('  Input:  %.3e J\n', energy_input);
    fprintf('  NP:  %.3e J\n', energy_particle);
    fprintf('  Medium:    %.3e J\n', energy_medium);
    fprintf('  Diff:           %.3e J (%.2f%%)\n', ...
        energy_input - (energy_particle + energy_medium), ...
        100*abs(energy_input - (energy_particle + energy_medium))/energy_input);
    pause(0.01)
    q_cond = -k_l * (T_l(2,n+1) - T_l(1,n+1)) / dr;
    q_conv = h * (T_s(n+1) - T_l(1,n+1));
    flux_residual = abs((q_cond - q_conv)/max(q_cond,q_conv))*100
end
end

T_particle=T_s;
T_med=T_l;


%Part to calculate sigma_M
lambda = lambda_x;
k_s = 2*pi*n_med / lambda;
prefactor = (4 * pi^2 * n_med^2) / (lambda^4) * (dn_dT)^2;

t1 = 0;
t2 = 130e-9;
t_idx1 = find(time >= t1, 1);
t_idx2 = find(time >= t2, 1);

NA=0.95;
chi_array = linspace(pi-asin(NA), pi, 300);
% chi_array = linspace(pi-pi/180*7.5, pi, 300);

sin_chi = sin(chi_array);
f_p_array = 2*pi - pi * sin_chi.^2;

sigma_array = zeros(1, t_idx2);

for nt = t_idx1:t_idx2
    Delta_T = T_l(:, nt) - T0;
    C_array = zeros(size(chi_array));
    
    %Fourier transform for each angle
    for i = 1:length(chi_array)
        chi = chi_array(i);
        k = 2 * k_s * sin(chi/2);
        kr = k * r;
        sinc_kr = sin(kr)./kr;
        sinc_kr(kr == 0) = 1;
        
        integrand = Delta_T .* sinc_kr' .* r'.^2;
        FT = 4 * pi * trapz(r, integrand);
        
        C_array(i) = prefactor * abs(FT).^2 * f_p_array(i);
    end
    
    % Integrate over angles
    sigma_array(nt) = trapz(chi_array, C_array .* sin_chi);
end

% Average over time
avg_sigma = trapz(time(t_idx1:t_idx2), sigma_array(t_idx1:t_idx2)) / (time(t_idx2) - time(t_idx1));

%Output
sigma_medium=avg_sigma;
distance=r;
end
R_NP=logspace(log10(25e-9), log10(134e-9), 40); %NP sizes range

lambda_IR_vac=10000/1727*1e-6; %pump wavelength in vacuum
lambda_vac=515e-9; %probe wavelength in vacuum

n_PMMA_IR= 1.5509 - 1i*0.349; %PMMA refraction index at lambda_IR

k_vac_IR=2*pi/lambda_IR_vac; 
k_vac=2*pi/lambda_vac; %corresponding wavevectors

n_nujol=1.477; 
n_air=1;

therm_expansion_coef=7e-5; %PMMA
dndT_PMMA=-1.2e-4;

dndT_nujol=-4e-4;

n_PMMA=1.4968 - 1i*1.5100e-7; %refraction index at 515 nm
m_nujol=n_PMMA/n_nujol;

%%absroption in air with Mie theory
q1=k_vac_IR*R_NP;
m=n_PMMA_IR;

for jj=1:numel(q1)
    N_max = fix(q1(jj) + 4.3*q1(jj)^(1/3)+1);
    Q_weak(jj)=0;
    Q_scat(jj)=0;
    for ii=1:N_max
        an=a_n(q1(jj),m,ii);
        bn=b_n(q1(jj),m,ii);
        Q_weak(jj)=Q_weak(jj)+2/q1(jj)^2*(2*ii+1)*real(an+bn);
        Q_scat(jj)=Q_scat(jj)+2/q1(jj)^2*(2*ii+1)*(an*conj(an)+bn*conj(bn));
    end
end
Q_abs=Q_weak-Q_scat;
sigma_abs_air=pi*R_NP.^2.*Q_abs;

%%absroption in nujol with Mie theory
q1=k_vac_IR*R_NP*n_nujol;
m=m/n_nujol;
for jj=1:numel(q1)
    N_max = fix(q1(jj) + 4.3*q1(jj)^(1/3)+1);
    Q_weak(jj)=0;
    Q_scat(jj)=0;
    for ii=1:N_max
        an=a_n(q1(jj),m,ii);
        bn=b_n(q1(jj),m,ii);
        Q_weak(jj)=Q_weak(jj)+2/q1(jj)^2*(2*ii+1)*real(an+bn);
        Q_scat(jj)=Q_scat(jj)+2/q1(jj)^2*(2*ii+1)*(an*conj(an)+bn*conj(bn));
    end
end
Q_abs=Q_weak-Q_scat;
sigma_abs_nujol=pi*R_NP.^2.*Q_abs;

NA=0.95;

theta_min=pi-asin(NA); %Lens
% theta_min=pi-pi/180*7.5; %For interf 7.5 grad

theta=linspace(theta_min,pi, 200); %angle grid
d_theta=theta(2)-theta(1); %step
% load('7_5_grad_final_22');
for kk=1:numel(R_NP)
    kk %count
    tic
    %functions to calculate temperature profile and scattering of the
    %medium
    [T_med_nujol, T_particle_nujol, sigma_M_nujol(kk), distance, time] = get_temp_sigma_medium(R_NP(kk),sigma_abs_nujol(kk),lambda_vac,"nujol");
    [T_med_air, T_particle_air, sigma_M_air(kk), distance, time] = get_temp_sigma_medium(R_NP(kk),sigma_abs_air(kk),lambda_vac,"air");
        
    T_max_air(kk)=max(T_particle_air);
    T_max_nujol(kk)=max(T_particle_nujol);
    
    %calculated sigma_hot and sigma_cold for air and nujol at every moment
    %of time and for all angles from grid
    for tt=1:numel(time)
        
        %average nujol ref. index close to particle
        mn_nujol=n_nujol+mean(T_med_nujol(1:515,tt)-300)*dndT_nujol;
        
        %change of NP
        m_nujol=(n_PMMA+dndT_PMMA*(T_particle_nujol(tt)-300))/(mn_nujol);
        q_n=2*pi/lambda_vac*R_NP(kk)*(1+therm_expansion_coef*(T_particle_nujol(tt)-300))*mn_nujol;
        
        m_air=(n_PMMA+dndT_PMMA*(T_particle_air(tt)-300));
        q_a=2*pi/lambda_vac*R_NP(kk)*(1+therm_expansion_coef*(T_particle_air(tt)-300))*n_air;
               
        for ii=1:numel(theta)
            Q_scat_back_nujol(ii)=pi/k_vac^2/mn_nujol^2*sin(theta(ii))*(abs(S1(q_n,m_nujol,theta(ii)))^2+abs(S2(q_n,m_nujol,theta(ii)))^2);
            Q_scat_back_air(ii)=pi/k_vac^2/n_air^2*sin(theta(ii))*(abs(S1(q_a,m_air,theta(ii)))^2+abs(S2(q_a,m_air,theta(ii)))^2);
        end
        %sigma at every time step
        Sigma_scat_particle_nujol(tt)=trapz(theta,Q_scat_back_nujol);
        Sigma_scat_particle_air(tt)=trapz(theta,Q_scat_back_air);
    end
    sigma_scat_air_cold(kk) = Sigma_scat_particle_air(1);
    sigma_scat_nujol_cold(kk) = Sigma_scat_particle_nujol(1);
    
    sigma_scat_air_hot(kk)=trapz(time,Sigma_scat_particle_air)/130e-9;
    sigma_scat_nujol_hot(kk)=trapz(time,Sigma_scat_particle_nujol)/130e-9;
    
    Delta_sigma_NP_nujol(kk) = trapz(time,Sigma_scat_particle_nujol-Sigma_scat_particle_nujol(1))/130e-9;
    Delta_sigma_NP_air(kk) = trapz(time,Sigma_scat_particle_air-Sigma_scat_particle_air(1))/130e-9;  
    toc
end

% save('NA_grad_final','Delta_sigma_NP_air','Delta_sigma_NP_nujol','R_NP','therm_expansion_coef','dndT_PMMA','sigma_scat_air_hot','sigma_scat_air_cold','sigma_scat_nujol_hot','sigma_scat_nujol_cold','sigma_M_air','sigma_M_nujol','T_max_air','T_max_nujol')

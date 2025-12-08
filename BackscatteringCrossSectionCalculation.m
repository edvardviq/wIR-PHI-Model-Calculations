global R_NP Signal_for_fit
R_NP=logspace(log10(10e-9), log10(1000e-9), 50);
lambda=515e-9;

n_PMMA =1.4968 - 1i*1.5100e-7;

n_nujol=1.477;
n_air=1;

theta=pi/2:pi/400:pi;
k_vac=2*pi/lambda;

m_nujol = n_PMMA/n_nujol;
m_air = n_PMMA;

for jj=1:numel(R_NP)
    q_n = k_vac*n_nujol*R_NP(jj);
    q_a = k_vac*R_NP(jj);
    for ii=1:numel(theta)
        Q_scat_back_nujol(ii)=pi/k_vac^2/n_nujol^2*sin(theta(ii))*(abs(S1(q_n,m_nujol,theta(ii)))^2+abs(S2(q_n,m_nujol,theta(ii)))^2)*pi/400;
        Q_scat_back_air(ii)=pi/k_vac^2/n_air^2*sin(theta(ii))*(abs(S1(q_a,m_air,theta(ii)))^2+abs(S2(q_a,m_air,theta(ii)))^2)*pi/400;
    end
    Sigma_scat_nujol(jj) =sum(Q_scat_back_nujol);
    Sigma_scat_air(jj) = sum(Q_scat_back_air);
end

dn=0.0001;
n_PMMA = n_PMMA + dn;

m_nujol = n_PMMA/n_nujol;
m_air = n_PMMA;

for jj=1:numel(R_NP)
    q_n = k_vac*n_nujol*R_NP(jj);
    q_a = k_vac*R_NP(jj);
for ii=1:numel(theta)
        Q_scat_back_nujol_dn(ii)=pi/k_vac^2/n_nujol^2*sin(theta(ii))*(abs(S1(q_n,m_nujol,theta(ii)))^2+abs(S2(q_n,m_nujol,theta(ii)))^2)*pi/400;
        Q_scat_back_air_dn(ii)=pi/k_vac^2/n_air^2*sin(theta(ii))*(abs(S1(q_a,m_air,theta(ii)))^2+abs(S2(q_a,m_air,theta(ii)))^2)*pi/400;
end
   Sigma_scat_nujol_dn(jj) =sum(Q_scat_back_nujol_dn);
   Sigma_scat_air_dn(jj) = sum(Q_scat_back_air_dn);
end

d_sigma_dn_nujol = (Sigma_scat_nujol_dn-Sigma_scat_nujol)/dn; 
d_sigma_dn_air = (Sigma_scat_air_dn-Sigma_scat_air)/dn; 

dndT_PMMA=-1.2e-4;
dRdT_PMMA=R_NP*7e-5;

fig1=figure('Color','white','Units','normalized','position',[0.05 0.05 0.8 0.8]);

loglog(R_NP*1e9,Sigma_scat_air,'s','MarkerFaceColor','k','MarkerEdgeColor','k','MarkerSize',14)
hold on

Signal_for_fit=Sigma_scat_air;

x0=[(1.32e-28)^(1/6) sqrt(1.29)];
pr1=fminsearch(@lsSquare,x0);

fn1=1./(pr1(1)^6./R_NP.^6 + pr1(2)^2./R_NP.^2);
plot(R_NP*1e9,fn1,'r','LineWidth',2.5);

B=pr1(1)^6;
A=pr1(2)^2;

grid on
xlabel('$r$ (nm)','interpreter','latex','Color','black')
ylabel('$\sigma_\textrm{backscat}$ (m$^2$)','interpreter','latex','Color','black')
set(gca,'FontSize',30,'YLim',[1e-21 1e-11],'ticklabelinterpreter','latex','Ytick',[1e-21 1e-16 1e-11],'XColor','black','YColor','black')

lg=legend('Mie theory for PMMA in air', 'Fit with $A$ = 1.29; $B$ = 1.32$\times$10$^{-28}$ m$^4$','Location','SouthEast');
lg.Interpreter = 'latex';

% dlmwrite('Scat_back_fit_air.txt',[R', Y', fn_wrt'],'delimiter','\t','precision',5)
% dlmwrite('Scat_back_fit_air_A_B.txt',[A, B],'delimiter','\t','precision',5)
% saveas(gcf,'BackScat_Fit_PMMA_air','png')

fig2=figure('Color','white','Units','normalized','position',[0.05 0.05 0.8 0.8]);

loglog(R_NP*1e9,Sigma_scat_air,'s','MarkerFaceColor','k','MarkerEdgeColor','k','MarkerSize',14)
hold on
loglog(R_NP*1e9, d_sigma_dn_air, 'd')

plot(R_NP*1e9,1./(pr1(1)^6./R_NP.^6 + pr1(2)^2./R_NP.^2),'r','LineWidth',2.5);
hold on
d_sigma_dR_PMMA_air = 2*R_NP.^5.*(pr1(2)^2*R_NP.^4 + 3*pr1(1)^6)./(pr1(2)^2*R_NP.^4 + pr1(1)^6).^2;

Signal_for_fit=d_sigma_dn_air;
x0=[1e-5 1];
pr2=fminsearch(@lsSquare,x0);

d_sigma_dn_PMMA_air = 1./(pr2(1)^6./R_NP.^6 + pr2(2)^2./R_NP.^2);
plot(R_NP*1e9,d_sigma_dn_PMMA_air,'r','LineWidth',2.5);

delta_sigma_n = d_sigma_dn_PMMA_air*dndT_PMMA;
delta_sigma_R = d_sigma_dR_PMMA_air.*dRdT_PMMA;

fig3=figure('Color','white','Units','normalized','position',[0.05 0.05 0.8 0.8]);

semilogx(R_NP*1e9, abs(delta_sigma_n)./(abs(delta_sigma_n) + abs(delta_sigma_R)),'s','MarkerFaceColor','r','MarkerEdgeColor','r','MarkerSize',14)
hold on
semilogx(R_NP*1e9, abs(delta_sigma_R)./(abs(delta_sigma_n) + abs(delta_sigma_R)),'s','MarkerFaceColor','b','MarkerEdgeColor','b','MarkerSize',14)

% dlmwrite('Delta_sigma_air.txt',[R' d_n_air_norm' d_r_air_norm'],'delimiter','\t','precision',5)
% saveas(gcf,'Delta_sigma_n_r_air','jpeg');

fig4=figure('Color','white','Units','normalized','position',[0.05 0.05 0.85 0.85]);

loglog(R_NP*1e9,Sigma_scat_nujol,'s','MarkerFaceColor','k','MarkerEdgeColor','k','MarkerSize',14)
hold on
loglog(R_NP*1e9, d_sigma_dn_nujol, 'd')

x0=[1e-7 1];
Signal_for_fit=Sigma_scat_nujol;
pr3=fminsearch(@lsSquare,x0);

fn3=1./(pr3(1)^6./R_NP.^6 + pr3(2)^2./R_NP.^2);
plot(R_NP*1e9,fn3,'r','LineWidth',2.5);
d_sigma_dR_PMMA_nujol = 2*R_NP.^5.*(pr3(2)^2*R_NP.^4 + 3*pr3(1)^6)./(pr3(2)^2*R_NP.^4 + pr3(1)^6).^2;

Signal_for_fit=d_sigma_dn_nujol;
x0=[1e-9 1e-7];
pr4=fminsearch(@lsSquare,x0);

d_sigma_dn_PMMA_nujol = 1./(pr4(1)^6./R_NP.^6 + pr4(2)^2./R_NP.^2);
plot(R_NP*1e9,d_sigma_dn_PMMA_nujol,'r','LineWidth',2.5);

delta_sigma_n_nujol = d_sigma_dn_PMMA_nujol*dndT_PMMA;
delta_sigma_R_nujol = d_sigma_dR_PMMA_nujol.*dRdT_PMMA;

fig5=figure('Color','white','Units','normalized','position',[0.05 0.05 0.85 0.85]);
semilogx(R_NP*1e9, abs(delta_sigma_n_nujol)./(abs(delta_sigma_n_nujol) + abs(delta_sigma_R_nujol)),'s','MarkerFaceColor','r','MarkerEdgeColor','r','MarkerSize',14)
hold on
semilogx(R_NP*1e9, abs(delta_sigma_R_nujol)./(abs(delta_sigma_n_nujol) + abs(delta_sigma_R_nujol)),'s','MarkerFaceColor','b','MarkerEdgeColor','b','MarkerSize',14)

xlabel('$r$ (nm)','interpreter','latex');
ylabel('Normalized $\Delta \sigma$','interpreter','latex');
grid on

set(gca,'FontSize',30,'ticklabelinterpreter','latex','Xcolor','k','YColor','k')
% title('PMMA in nujol','interpreter','latex')

lg2=legend('$\Delta \sigma_n$','$\Delta \sigma_r$','Location','east');
lg2.Interpreter = 'latex';

d_n_nujol_norm=abs(delta_sigma_n_nujol)./(abs(delta_sigma_n_nujol) + abs(delta_sigma_R_nujol));
d_r_nujol_norm=abs(delta_sigma_R_nujol)./(abs(delta_sigma_n_nujol) + abs(delta_sigma_R_nujol));

% % dlmwrite('Delta_sigma_nujol.txt',[R' d_n_nujol_norm' d_r_nujol_norm'],'delimiter','\t','precision',5)
% % saveas(gcf,'Delta_sigma_n_r_nujol','jpeg');

function ff = lsSquare(p)
global R_NP Signal_for_fit

fn= 1./(p(1)^6./R_NP.^6 + p(2)^2./R_NP.^2);
ff=sum((log(Signal_for_fit(Signal_for_fit>0)) - log(fn(Signal_for_fit>0))).^2);
if p(1)<0 || p(2)<0
    ff=inf;
end
end
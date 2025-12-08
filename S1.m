function ss=S1(q,n,theta)
N_max = fix(q + 4.3*q.^(1/3)+1);
ss=0;
for ii=1:N_max
    ss=ss+(2*ii+1)/(ii*(ii+1))*(a_n(q,n,ii)*pi_n(ii,theta)+b_n(q,n,ii)*tau_n(ii,theta));
end
function an=a_n(q,n,N)
x=q;
y=q*n;
an=(psi_1(y,N)*psi_0(x,N)-n*psi_1(x,N)*psi_0(y,N))/(psi_1(y,N)*xi_0(x,N)-n*xi_1(x,N)*psi_0(y,N));
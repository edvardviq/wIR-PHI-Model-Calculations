function bn=b_n(q,n,N)
x=q;
y=q*n;
bn=(n*psi_1(y,N)*psi_0(x,N)-psi_1(x,N)*psi_0(y,N))/(n*psi_1(y,N)*xi_0(x,N)-xi_1(x,N)*psi_0(y,N));
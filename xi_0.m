function xi0=xi_0(X,N)
xi0=sqrt(pi*X/2)*besselh(N+1/2,2,X);
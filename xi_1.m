function xi1=xi_1(X,N)
xi1=sqrt(pi*X/2)*1/2*(besselh(N-1+1/2,2,X)-besselh(N+1+1/2,2,X))+besselh(N+1/2,2,X)*sqrt(pi/2)*1/2*sqrt(1/X);
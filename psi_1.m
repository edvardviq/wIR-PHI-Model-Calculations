function ps1=psi_1(X,N)
ps1=sqrt(pi*X/2)*1/2*(besselj(N-1+1/2,X)-besselj(N+1+1/2,X))+besselj(N+1/2,X)*sqrt(pi/2)*1/2*sqrt(1/X);
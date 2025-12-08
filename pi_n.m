function pp=pi_n(n,theta)
u=cos(theta);
    p(1)=1;
    t(1)=u;
    p(2)=3*u;
    t(2)=3*cos(2*acos(u));
    if n>2
    for n1=3:n
        p1=(2*n1-1)./(n1-1).*p(n1-1).*u;
        p2=n1./(n1-1).*p(n1-2);
        p(n1)=p1-p2;
        t1=n1*u.*p(n1);
        t2=(n1+1).*p(n1-1);
        t(n1)=t1-t2;
    end
    end
pp=p(n);
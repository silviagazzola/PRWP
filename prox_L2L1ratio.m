function e=prox_L2L1ratio(y,mu)


n=length(y(:));
y1 = norm(y,1);
y2 = norm(y,2);
%-------------------------- analytic solve for a
c1=4/y1^2*mu;
c2=4/y1*sqrt(mu);
c3=4*(n*y2^2/y1^2-1);
p=[c2,c3-c1,2*c2,-2*c1,c2,-c1]; % 5-order polynomial coefficients
x=roots(p);
x=min(x(real(x) > 0 & imag(x) == 0));
a = sqrt(mu)/x;
b=-(1/(2*n))*(1/x^2-1)*y1+(1/(2*n))*sqrt((1/x^2-1)^2*y1^2+4*n*(1/x^2)*y2^2);

e= sign(y).*(a^2/(a^2+mu)*abs(y) + mu*b/(a^2+mu));


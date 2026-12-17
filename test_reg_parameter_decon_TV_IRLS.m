clear, clc, close all
n=1000;

m = zeros(n,1);
m(n/2+(-300:300))=1;
m(n/2+(-100:100))=2;
w=exp(-linspace(0,1,n).^2/2/0.05^2);
G=toeplitz(w,w);
G=diag(1./sum(G,2))*G;
set(gcf,'position',[2800 100  400 400])
subplot(221)


rng(16)

e0 = 0.1*randn(n,1);
d = G*m + e0;
%
D=drivop(m,1);
Q=eye(n);
alpha=0.01;
lambda = zeros(n,1);

maxit = 100;
WP = zeros(maxit,1);
MSE = zeros(maxit,1);
MU = zeros(maxit,1);

for k=1:maxit
   %--------- Model update       --------
   mh = (G'*G + alpha*D'*Q*D)\(G'*d);
   Q = diags(1./sqrt((D*mh).^2+1e-25));
   %--------- Proximity operator --------
    y = fft(G*mh-d) - lambda;

    beta=1/4*(norm(y,1)+sqrt(n)*norm(y,2))^2;
    e=prox_L2L1ratio(y,0.1*beta);

    WP(k) = norm(fft(G*mh-d),2)^2/norm(fft(G*mh-d),1)^2;
    MSE(k)=norm(mh-m)^2/n;
    %-------- Newton update of regularization parameter -----------------
    y = real(ifft(e+lambda))+d;
    A = G'*G+alpha*D'*Q*D;
    z = G'*d;
    xx = mh;
    ee = G*xx-y;
    u=A\(D'*Q*D*xx);
    J = G*u;
    df = -ee'*J;
    d2f = J'*J ;%+ 2*u(:,1)'*(D'*Q*D)*u(:,2);
    alpha= alpha - df/d2f;
    %----------------------------------------------------------------------
    lambda = lambda + (e - fft(G*((G'*G + alpha*D'*Q*D)\(G'*d)) - d));

    MU(k)=alpha;
    subplot(221)
    plot(d);hold on;plot(G*mh); hold off
    subplot(222)
    plot(mh);
    subplot(223)
    plot(WP(1:k));
    subplot(224)
    cla;plot(MU(1:k)); 

    drawnow
end

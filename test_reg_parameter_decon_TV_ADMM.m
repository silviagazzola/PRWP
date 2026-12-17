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

D=drivop(m,1);
alpha=1000;
gamma=1000;
p = zeros(n,1);
q=p;
lambda = zeros(n,1);

GtG=G'*G;
DtD=D'*D;

maxit = 500;
ALPHA = zeros(maxit,1);

for k=1:maxit
    m = (GtG + alpha*DtD)\(G'*d + alpha*D'*(p+q));
    p = sign(D*m-q).*max(abs(D*m-q) - 0.1*max(abs(D*m-q)),0);
    q = q + p-D*m;
    %---------------- Proximity operator update 
    y = fft(G*m-d) - lambda;

    mu_peak=1/4*(norm(y,1)+sqrt(n)*norm(y,2))^2;
    e=prox_L2L1ratio(y,0.1*mu_peak);

    %%-------------------------------Newton method -------------------------
    y = real(ifft(e+lambda))+d;
    ee = G*m-y;
    u=(GtG + alpha*DtD)\(D'*((p+q)-D*m));
    J = G*u;
    df = -ee'*J;
    d2f = J'*J ;
    alpha= alpha + df/d2f;
    %     %----------------------------------------------------------------------
    lambda = lambda + (e - fft(G*m - d));

    ALPHA(k)=alpha;
    if mod(k,100)==0
        subplot(221)
        plot(d);hold on;plot(G*m); hold off
        subplot(222)
        plot(m);
        subplot(224)
        cla;plot(ALPHA(1:k));
        drawnow
    end
end

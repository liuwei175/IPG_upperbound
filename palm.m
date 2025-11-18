function [funtionvalue,gradienteval,feasivio,kktvio,kktvio1] = palm(A0, b0 , funf, gradfun, opts)
%Considering the following programming:
% min_x f(x)  + g(A0 x +b0) s.t. A1 x + b1 =0

indexforab=1;

%% tau equals 2L_f
if isfield(opts,'sigma');    sigma   = opts.sigma;    else,  sigma   = 1;  end
if isfield(opts,'eps');     eps   = opts.eps;    else,  eps   = 1e-3;  end
if isfield(opts,'rho');     rho   = opts.rho;    else,  rho   = 1;  end
if isfield(opts,'innereps');     innereps   = opts.innereps;    else,  innereps   = 1e-5;  end
if isfield(opts,'tau');    tau    = opts.tau;    else,  tau    = 2;  end 
if isfield(opts,'A1');    A1    = opts.A1;    else,  indexforab =0; A1 = 0;  end
if isfield(opts,'b1');    b1    = opts.b1;    else,  indexforab =0; b1 = 0 ; end
if isfield(opts,'maxiter');    maxiter    = opts.maxiter;    else,  maxiter =1000;  end
if isfield(opts,'maxiterinner');    maxiterinner    = opts.maxiterinner;    else,  maxiterinner =20;  end
if isfield(opts,'regu');    regu    = opts.regu;    else,  regu =0;  end 

%%
AA01 = [A0 ; A1];
LD = svds(AA01,1);
kappa = LD / svds(AA01,1,'smallestnz');
kappa = max(20,ceil(2*sqrt(2)*kappa));
LD = LD*LD/tau;

[n0,d] = size(A0);
n1 = size(A1,1);

if indexforab>0
    xk = A1\b1;
else
    xk = rand(d,1);
end

yk = A0 * xk +b0;

feasivio = zeros(maxiter,1);
gradienteval = zeros(maxiter,1);
funtionvalue = zeros(maxiter,1);
kktvio = zeros(maxiter,1);
kktvio1 = zeros(maxiter,1);

switch regu
    case 0
        fung = @(x) 0;
        proxg = @(x,sigma)  x;
        proxgstar = @(xx,eta) xx;
    case 1
        fung = @(x) norm(x,1);
        proxg = @(x,sigma)  proxl1(x,sigma);
        proxgstar = @(xx,eta) proxgl1(xx,eta);
    case 2
        fung = @(x) norm(x,2);
        proxg = @(x,sigma)  proxl2(x,sigma);
        proxgstar = @(xx,eta) (xx - eta*proxg(xx/eta,1/eta));
    case 22
        fung = @(x) x'*x;
        proxg = @(x,sigma)  proxl22(x,sigma);
        proxgstar = @(xx,eta) proxl22(xx,eta);
end


gamma1 = zeros(n0,1);
gamma2 = zeros(n1,1);

A0A0 = A0'* A0;
A1A1 = A1'* A1;
A1b1 = A1'* b1;
A0b0 = A0'* b0;
A1gamma2 = A1'*gamma2;
A0gamma1 = A0'*gamma1;
rklhs    = sigma * A1A1 + sigma* A0A0 + rho* eye(d);
aaa = AA01'*AA01;
LDD  = max(eig(aaa))+ rho;

%fprintf('ALM:\n');

for i = 1: maxiter
    

    A0yk     = A0'*yk;
    A0b0A0yk = A0b0-A0yk;
    rkrhs       = rho*xk + A1gamma2 + A0gamma1 - sigma*A1b1 - sigma*A0b0;

    [xkmin,gradientstep,~] = nesterovgradientforx(xk,gradfun,proxg,rklhs,rkrhs,A0,b0,gamma1,sigma,LDD,kappa,maxiterinner,1e-4);
    %[xk,gradientstep,gradientvio] = nesterovgradient(xk,lfk,tau,LD,kappa,maxiterinner,innereps,sigma,d,A0A0,A1A1,A1b1,A1gamma2,A0gamma1,A0b0A0yk);
    %xkmin = rklhs \ rkrhs;
    gradienteval(i) = gradientstep+3;

    xkgap = xkmin - xk;
    xk = xkmin;

    %kktvio1(i) = gradientvio(end);
    
    Axb= A0*xk + b0;
    
    ykk = proxg(gamma1 /sigma + Axb, 1/sigma);
    
    kktvio(i) = sigma*norm(A0'*(yk-ykk),2);
    
    yk=ykk;
    
    gamma1 = gamma1 - sigma * (Axb-yk);
    gamma2 = gamma2 - sigma * (A1*xk + b1);
    
    A1gamma2 = A1'*gamma2;
    A0gamma1 = A0'*gamma1;
    
    %gradienteval(i) = gradientstep+2;
    feasivio(i) = norm(Axb-yk,2) + norm(A1 *xk +b1,2);
    
    kktvio(i) = kktvio(i) + 2*norm(Axb-yk,2)+ 2*tau* norm(xkgap,2);
    
    funtionvalue(i) = funf(xk) + fung(ykk);
    
    %fprintf('FV:%.5f, GS: %d, KKTVIO:%.5f, FEASVIO:%.5f\n',funtionvalue(i), sum(gradienteval), kktvio(i), feasivio(i));
    
    if funtionvalue(i) > 1000 || isnan(funtionvalue(i))
        fprintf('ALM\n');
        break;
    end

    if  kktvio(i)<eps && feasivio(i) <eps
        funtionvalue(funtionvalue==0)=[];
        feasivio(feasivio==0)=[];
        gradienteval(gradienteval==0)=[];
        kktvio1(kktvio1==0)=[];
        kktvio(kktvio==0)=[];
        break;
    end

    
end


end


function [x,gradientstep,gradient] = nesterovgradientforx(xk,gradfun,proxg,rklhs,rkrhs,A0,b0,gamma1,sigma,LD,kappa,maxiterinner,innereps)
    
    x = xk;
    xmid = x;
    yk = proxg(gamma1 /sigma +  A0*xk + b0, 1/sigma);
    gradientstep = 2*kappa*maxiterinner;
    
    for  j = 1: maxiterinner
        alpha=1;
        for s = 1:kappa
            G = rklhs * xmid + gradfun(xmid) - rkrhs- sigma* A0'*yk;
            xlatter = xmid - G/LD;
            alpha1 = 1 + sqrt(1+4*alpha*alpha);
            alpha1 = alpha1/2;
            xmid = xlatter + (alpha-1)/(alpha1)*(xlatter- x); 
            yk = proxg(gamma1 /sigma +  A0*xmid + b0, 1/sigma);
            x = xlatter; 
            alpha = alpha1;
            gradient = norm(xmid-xlatter,2) + norm(G,2);
            if gradient<innereps
                gradientstep = 2*(j-1)*kappa+2*s;
                break;
            end
        end
        if gradient<innereps
                gradientstep = 2*(j-1)*kappa+2*s;
                break;
        end
    end
    
end


function rr = proxl1(x,sigma)
    y = abs(x) - sigma;
    rr = y.*sign(y);
    rr(y<0) = 0;
end


function rr = proxgl1(x,sigma)
    rr =x;
    rr(rr>1) =1;
    rr(rr<-1) =-1;
end

function rr = proxl2(x,sigma)
    rr = max(0, 1-sigma/ norm(x,2))*x;
end

function rr = proxl22(x,sigma)
    rr = x /(1+2*sigma);
end
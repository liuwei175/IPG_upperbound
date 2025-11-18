function [funtionvalue,gradienteval,feasivio,kktvio,kktvio1] = ipg_pdr(A0, b0 , funf, gradfun, opts)
%Considering the following programming:
% min_x f(x)  + g(A0 x +b0) s.t. A1 x + b1 =0

indexforab=1;

%% tau equals 2L_f
if isfield(opts,'sigma');    sigma   = opts.sigma;    else,  sigma   = 1;  end
if isfield(opts,'eps');     eps   = opts.eps;    else,  eps   = 1e-3;  end
if isfield(opts,'innereps');     innereps   = opts.innereps;    else,  innereps   = 1e-4;  end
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

rklhs = AA01'*AA01;
LDD  = max(eig(rklhs))/tau;

[~,d] = size(A0);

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



%fprintf('PG-RPD:\n');

for i = 1: maxiter
    
    lfk = gradfun(xk) ; 
    
    
    [gamma1,gamma2,gradientstep,gradient] = nesterovgradient(xk,yk,lfk,tau,A0,A1,b0,b1,LDD,kappa,maxiterinner,proxgstar,innereps);
    
    kktvio1(i) = gradient(end);
    
    xkgap = lfk + A1'*gamma2+ A0' * gamma1;
    
    xk = xk - 1/tau * (xkgap);
    yk = proxg(gamma1 /sigma + A0*xk + b0, 1/sigma);
    
    ykk = A0*xk + b0;
    xkgap(ykk==0)=0;
    
    kktvio(i) = tau*norm(xkgap,2);
    
    gradienteval(i) = gradientstep+2;
    feasivio(i) = norm(ykk-yk,2) + norm(A1 *xk +b1,2);
    funtionvalue(i) = funf(xk) + fung(ykk);

    %fprintf('FV:%.5f, GS: %d, KKTVIO:%.5f, FEASVIO:%.5f\n',funtionvalue(i), sum(gradienteval), kktvio(i), feasivio(i));
    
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

function [gamma1,gamma2,gradientstep,gradient] = nesterovgradient(xk,yk,lfk,tau,A0,A1,b0,b1,LD,kappa,maxiterinner,proxgstar,innereps)
    
    gamma1 = zeros(size(yk));
    gamma1mid = gamma1;
    gamma2 = zeros(size(A1*xk));
    gamma2mid = gamma2;
     gradientstep =  kappa*maxiterinner;
    for  j = 1: maxiterinner
        alpha=1;
        for s = 1:kappa
            G = A0'*gamma1mid + A1'*gamma2mid + lfk - tau *xk;
            G = G/tau;
            G1 = A0 * G -b0;
            G2 = A1 * G -b1;
            gamma1latter = proxgstar(gamma1mid - G1/LD,1/LD);
            gamma2latter = gamma2mid - G2/LD;
            alpha1 = 1 + sqrt(1+4*alpha*alpha);
            alpha1 = alpha1/2;
            gamma1mid = gamma1latter + (alpha-1)/(alpha1)*(gamma1latter- gamma1);
            gamma2mid = gamma2latter + (alpha-1)/(alpha1)*(gamma2latter- gamma2);
            gamma1 = gamma1latter;
            gamma2 = gamma2latter;
            alpha = alpha1;
            gradient = norm(gamma1mid-gamma1latter,2) + norm(G2,2);
            if gradient<innereps
                gradientstep =  (j-1)*kappa+s;
                break;
            end
        end   
        if gradient<innereps
            gradientstep =  (j-1)*kappa+s;
            break;
        end
    end
    %gradientstep = j*s;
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
%Considering the following programming:
% min_x x' Q x /2 + g(A0 x +b0) s.t. A1 x + b1 =0

%clear; close all;
seednum = 20;

% n0<d, n1<d
% it would be better if n0+n1<d

dset = [100,1000,2000];

% dnum = 1;
% kappaA = 1/2;
% rhonum = 1;

d      = dset(dnum);
n0   = d/2;
n1   = d/5*2;
num_trial = 1;
tol       = 1e-3;

% out1    = cell(rhonum,num_trial);
% out2    = cell(rhonum,num_trial);
% out3    = cell(rhonum,num_trial);

for hardness = rhonum %1:rhonum
    if hardness == 1
        temp = - 0.1;
    end

    if hardness == 2
        temp = - 1;
    end

    if hardness == 3
        temp = - 5;
    end
    
    LFF    = -10*temp;


    %% Gaussian random case

    for num = 1:num_trial


        [QA, ~] = qr(randn(n0+n1));  % Q is orthogona
          % U ∈ R^{n × n}
        V = randn(d,n0+n1);
        % Step 2: Create a diagonal matrix with eigenvalues spanning the condition number
        lambda_max = 1;  % Set the maximum eigenvalue
        lambda_min = lambda_max /  kappaA;  % Compute the minimum eigenvalue
        eigenvalues = linspace(lambda_min, lambda_max, min(n0+n1, d));  % Spread eigenvalues linearly
    
        % Step 3: Construct the SPD matrix A = QΛQ^T
        AAbar = QA(:, 1:min(n0+n1, d))  * diag(eigenvalues) * V';
     
        A0 = AAbar(1:n0,:);
        b0 = rand(n0,1);
        b0 = b0/norm(b0);
        
        A1 = AAbar((n0+1):end,:);
        b1 = rand(n1,1);
        b1 = b1/norm(b1);
 
        [U,~] = qr(randn(d));
        v = (LFF + temp)* max(0, rand(d,1)); % v ~ Gaussian.
        Q = U*diag(v)*U' + temp*eye(d);
        Q = (Q + Q') / 2; % symmetrization is important

        Lf = eigs(Q,1,'largestabs');
        
        opts.A1  =  A1;
        opts.b1  =  b1;
        opts.eps =  tol;
        opts.rho =  - temp;
        opts.tau =  Lf*1.1;
        opts.maxiter = 1000;
        opts.regu= 1;  %1 -- l1 norm,  2 -- l2 norm, 22  -- l2 norm square,
        opts.li  = -5;     % lower bound
        opts.ui  = 5;      % upper bound
        opts.theta = 1;
        
        gradfun = @(x) Q*x;
        functionf = @(x) x'*Q*x/2;
        
 
        [funtionvalue_ipg,gradienteval_ipg,feasivio_ipg,kktvio_ipg] = ipg_pdr(A0, b0, functionf, gradfun, opts);
        
 
        [funtionvalue_admm,gradienteval_admm,feasivio_admm,kktvio_admm] = admm(A0, b0, functionf, gradfun, opts);
        
 
        [funtionvalue_alm,gradienteval_alm,feasivio_alm,kktvio_alm] = palm(A0, b0, functionf, gradfun, opts);
        %[funtionvalue_alm1,gradienteval_alm1,feasivio_alm1,kktvio_alm1] = alm1(A0, b0, functionf, gradfun, opts);
    end
end

for i = 2: max(size(gradienteval_ipg))
    gradienteval_ipg(i) = gradienteval_ipg(i) + gradienteval_ipg(i-1);
end

for i = 2: max(size(gradienteval_admm))
    gradienteval_admm(i) = gradienteval_admm(i) + gradienteval_admm(i-1);
end

for i = 2: max(size(gradienteval_alm))
    gradienteval_alm(i) = gradienteval_alm(i) + gradienteval_alm(i-1);
end


colors = [0 0 0; 255 0 0; 0 0 255; 0 255 0; 255 0 255; 192 192 192; 128 128 105; 244 164 96; 8 46 84; 
                210 105 30; 61 89 171; 0 210 87; 0 255 127; 65 105 225;221 160 221; 227 23 13]/255;
lines   = {'-.' '--' ':' '-'};
figure
semilogy(gradienteval_ipg,kktvio_ipg, lines{4},'Marker','diamond','MarkerSize',10,'Color','r','linewidth',2);hold on
semilogy(gradienteval_admm, kktvio_admm, lines{4},'Marker','+','MarkerSize', 8,'Color',colors(3,:),'linewidth',2);hold on
semilogy(gradienteval_alm, kktvio_alm, lines{4},'Marker','*','MarkerSize', 8,'Color',colors(4,:),'linewidth',2);hold on
%% Plot results -- Convergence plot -- Purely stochastic gradient
hold off
grid on
xlabel('Grad','FontSize', 22, 'FontWeight', 'bold'); %ylim([5e-4,6e-2]);
ylabel('KKT violation','FontSize', 22, 'FontWeight', 'bold');
solvers = { ...
     'PG-RPD', 'ADMM', 'PALM'
    };
h = legend(solvers,'box','off','location','best');
set(h, 'FontSize', 20, 'FontWeight', 'bold');
set(gca,'linewidth',2.8);
set(gca,'fontsize',24,'fontweight','bold');
%set(gca, 'XTickLabel', get(gca, 'XTickLabel'), 'FontSize', 12);
set(gca, 'YTickLabel', get(gca, 'YTickLabel'), 'FontSize', 16);

saveas(gcf, ['./fig/kappa', num2str(1/kappaA), 'L',num2str(LFF), 'd', num2str(dnum) '.eps'], 'epsc');
saveas(gcf, ['./fig/kappa', num2str(1/kappaA), 'L', num2str(LFF), 'd', num2str(dnum), '.pdf']);
filename = ['./fig/kappa' num2str(1/kappaA) 'L' num2str(LFF) 'd' num2str(dnum) '.mat'];
save(filename, 'gradienteval_ipg', 'kktvio_ipg', 'gradienteval_admm', 'kktvio_admm', 'gradienteval_alm', 'kktvio_alm');


close all;
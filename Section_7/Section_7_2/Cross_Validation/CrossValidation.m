function [LOGLIK_StoFA] = CrossValidation(outputFile)

PATH = ['Outputs/',outputFile,'/'];
LIST = dir(PATH);
LIST = LIST([LIST.isdir]);
LIST = LIST(~ismember({LIST(:).name},{'.','..'}));

P = length(LIST);

for p = 1:P

    PATH = ['Outputs/',outputFile,'/',LIST(p).name,'/'];
    list = dir(PATH);
    list = list([list.isdir]);
    list = list(~ismember({list(:).name},{'.','..'}));

    L = length(list);

    SCORES = struct('nFactors',cell(L,1),'loglik',cell(L,1));

    for ll = 1:L

        PATH = ['Outputs/',outputFile,'/',LIST(p).name,'/',list(ll).name,'/results.mat'];
        AA = load(PATH);
        data = AA.data;
        param = AA.param;
        reg = AA.reg;
        setting = AA.setting;

        SCORES(ll).nFactors = list(ll).name(10:end);

        XX = data.X_rmv;

        K = param.K;
        N = size(XX,1);
        Q = size(data.Y,2);
        N0 = size(reg.D,1);

        PP = - 0.5*((XX-reg.D')./setting.BW').^2;
        PP = PP - max(PP,[],2);
        PP = exp(PP)./sum(exp(PP),2);

        LAMBDA_INV = pageinv((reg.LAMBDA+pagetranspose(reg.LAMBDA))./2);
        RR_INV = reshape(reshape(LAMBDA_INV,[K^2,N0])*PP',[K,K,N]);
        RR = pageinv((RR_INV+pagetranspose(RR_INV))./2);

        COV = pagemtimes(pagemtimes(param.BETA,RR),param.BETA') + diag(param.SIGMA);

        SCORES(ll).loglik = 0;

        if isinf(setting.nu)
            for n = 1:N
                SCORES(ll).loglik = SCORES(ll).loglik - 0.5.*data.Y_rmv(n,:)*(COV(:,:,n)\data.Y_rmv(n,:)');
            end
            SCORES(ll).loglik = SCORES(ll).loglik - 0.5.*sum(log(max(pageeig(COV),0)),"all") - 0.5.*N.*Q.*log(2.*pi);
            SCORES(ll).loglik = SCORES(ll).loglik/size(data.X_rmv,1);
        else
            for n = 1:N
                SCORES(ll).loglik = SCORES(ll).loglik - (setting.nu+Q)./2.*log(1+(1./setting.nu).*data.Y_rmv(n,:)*(COV(:,:,n)\data.Y_rmv(n,:)'));
            end
            SCORES(ll).loglik = SCORES(ll).loglik - 0.5.*sum(log(max(pageeig(COV),0)),"all");
            SCORES(ll).loglik = SCORES(ll).loglik + N.*(log(gamma((setting.nu+Q)/2))-log(gamma(setting.nu/2))-0.5.*Q.*log(setting.nu)-0.5.*Q.*log(pi));
            SCORES(ll).loglik = SCORES(ll).loglik/size(data.X_rmv,1);
        end
    end


    path = ['Outputs/',outputFile,'/',LIST(p).name,'/CV_results.mat'];
    save(path,'SCORES');

end


LOGLIK_StoFA = struct('K',cell(1,1));


PATH = ['Outputs/',outputFile,'/'];
list = dir(PATH);
list = list([list.isdir]);
list = list(~ismember({list(:).name},{'.','..'}));

L = length(list);

AA = load(['Outputs/',outputFile,'/Trial_001/nFactors_001/results.mat']);
KK = AA.setting.KK;

SCORE = zeros(KK,L);
LOGLIK_StoFA.K = (1:KK)';

for ll = 1:L
    path = [PATH,list(ll).name,'/CV_results.mat'];
    AA = load(path);
    for k = 1:size(SCORE,1)
        SCORE(k,ll) = SCORE(k,ll) + AA.SCORES(k).loglik;
    end
end
SCORE = sum(SCORE,2)/L;

LOGLIK_StoFA.SCORE = SCORE;

[~,AMAX] = max(SCORE);

LOGLIK_StoFA.nCluster = LOGLIK_StoFA.K(AMAX);



end
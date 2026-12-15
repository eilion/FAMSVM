function [SCORES] = CrossValidation(outputFile)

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
        YY = data.Y_rmv';

        K = param.K;
        N = size(XX,1);
        Q = size(data.Y,2);
        N0 = size(reg.D,1);

        PP = - 0.5*((XX-reg.D')./setting.BW').^2;
        PP = PP - max(PP,[],2);
        PP = exp(PP)./sum(exp(PP),2);

        LAMBDA_INV = pageinv((reg.LAMBDA+pagetranspose(reg.LAMBDA))./2);
        RR_INV = reshape(reshape(LAMBDA_INV,[K^2,N0])*PP',[K,K,N]);


        ZZ1 = reshape(pagemtimes(param.BETA'./param.SIGMA',YY),[K,1,N]);
        ZZ2 = pageinv(RR_INV+(param.BETA./sqrt(param.SIGMA))'*(param.BETA./sqrt(param.SIGMA)));
        if isinf(setting.nu)
            SCORES(ll).loglik = - 0.5.*sum(YY'.*(YY./param.SIGMA)',"all") + 0.5.*sum(ZZ1.*pagemtimes(ZZ2,ZZ1),"all") - 0.5.*N.*sum(log(param.SIGMA)) + 0.5.*sum(log(max(pagesvd(ZZ2,"vector"),1e-320)),"all") + 0.5.*sum(log(max(pagesvd(RR_INV,"vector"),1e-320)),"all");
            SCORES(ll).loglik = SCORES(ll).loglik - 0.5.*N.*Q.*log(2.*pi);
            SCORES(ll).loglik = SCORES(ll).loglik/N;
        else
            ZZ3 = sum(YY'.*(YY./param.SIGMA)',2) - squeeze(sum(ZZ1.*pagemtimes(ZZ2,ZZ1),1));
            SCORES(ll).loglik = - (setting.nu+Q)./2.*sum(log(max(1+ZZ3./nu0,1e-96))) + 0.5.*sum(log(max(pagesvd(ZZ2,"vector"),1e-320)),"all") + 0.5.*sum(log(max(pagesvd(RR_INV,"vector"),1e-320)),"all");
            SCORES(ll).loglik = SCORES(ll).loglik + N.*(gammaln((setting.nu+Q)/2)-gammaln(setting.nu/2)-0.5.*Q.*log(setting.nu)-0.5.*Q.*log(pi));
            SCORES(ll).loglik = SCORES(ll).loglik/N;
        end


        %{
        RR = pageinv((RR_INV+pagetranspose(RR_INV))./2);

        COV = pagemtimes(pagemtimes(param.BETA,RR),param.BETA') + diag(param.SIGMA);

        SCORES(ll).loglik = 0;

        if isinf(setting.nu)
            for n = 1:N
                SCORES(ll).loglik = SCORES(ll).loglik - 0.5.*data.Y_rmv(n,:)*(COV(:,:,n)\data.Y_rmv(n,:)');
            end
            SCORES(ll).loglik = SCORES(ll).loglik - 0.5.*N.*sum(log(max(pageeig(COV),1e-96)),"all") - 0.5.*N.*Q.*log(2.*pi);
            SCORES(ll).loglik = SCORES(ll).loglik/N;
        else
            for n = 1:N
                SCORES(ll).loglik = SCORES(ll).loglik - (setting.nu+Q)./2.*log(1+(1./setting.nu).*data.Y_rmv(n,:)*(COV(:,:,n)\data.Y_rmv(n,:)'));
            end
            SCORES(ll).loglik = SCORES(ll).loglik - 0.5.*N.*sum(log(max(pageeig(COV),1e-96)),"all");
            SCORES(ll).loglik = SCORES(ll).loglik + N.*(gammaln((setting.nu+Q)/2)-gammaln(setting.nu/2)-0.5.*Q.*log(setting.nu)-0.5.*Q.*log(pi));
            SCORES(ll).loglik = SCORES(ll).loglik/N;
        end
        %}
    end


    path = ['Outputs/',outputFile,'/',LIST(p).name,'/CV_results.mat'];
    save(path,'SCORES');

end



end
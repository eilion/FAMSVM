function [RESULTS,LOGLIK] = learnNFactors(data,param,reg,setting,HH,K,mode,RESULTS)

max_iters = 300;

nu0 = setting.nu;

YY = data.Y;
YY = YY./setting.Y_stdv;
YY = YY';

[Q,N] = size(YY);

YY1 = data.Y_rmv';

XX = data.X;
XX1 = data.X_rmv;
N1 = size(XX1,1);

X0 = reg.D;
N0 = size(X0,1);

BETA = normrnd(0,0.001,[Q,K]);
SIGMA = param.SIGMA;

LAMBDA = zeros(K,K,N0);
for d = 1:N0
    LAMBDA(:,:,d) = eye(K);
end


if strcmp(mode,'unconstraint')
    MASK = ones(K);
elseif strcmp(mode,'diagonal')
    MASK = eye(K);
end

HH_DET = length(HH);


WW = zeros(N,N0,length(HH));
for h = 1:length(HH)
    WW0 = - 0.5*((X0-XX')./HH(h)).^2;
    WW0 = WW0 - max(WW0,[],1);
    WW0 = exp(WW0)./sum(exp(WW0),1);
    WW(:,:,h) = WW0';
end


for r = 1:max_iters

    LAMBDA_INV = pageinv(LAMBDA);
    LAMBDA_INV = (LAMBDA_INV+pagetranspose(LAMBDA_INV))./2;
    RR_INV = reshape(reshape(LAMBDA_INV,[K^2,N0])*WW(:,:,HH_DET)',[K,K,N]);
    RR_INV = (RR_INV+pagetranspose(RR_INV))./2;

    PSI = pageinv(RR_INV+(BETA./sqrt(SIGMA))'*(BETA./sqrt(SIGMA)));
    CC = reshape(BETA'*(YY./SIGMA),[K,1,N]);
    ETA = pagemtimes(PSI,CC);

    if isinf(nu0)
        XI = ones(N,1);
    else
        XI = sum(YY'.*(YY./SIGMA)',2) - squeeze(pagemtimes(pagemtimes(pagetranspose(CC),PSI),CC));
        XI = (nu0+Q)./(nu0+XI);
        XI = max(XI,0);
    end

    if N0 > 1 && r > 1
        if rem(r,50) == 1

            TT = normrnd(0,1,[K,1,N]);
            [VV,DD] = pageeig((PSI+pagetranspose(PSI))./2);
            TT = reshape(sqrt(XI),[1,1,N]).*ETA + pagemtimes(pagemtimes(VV,sqrt(max(DD,0))),TT);
            % TT = ETA + pagemtimes(pagemtimes(VV,sqrt(max(DD,0))),TT);

            AA = pagemtimes(TT,pagetranspose(TT));
            TT = reshape(TT,[K,N]);

            LOGLIK0 = zeros(length(HH),1);

            ZZ1 = reshape(pagemtimes(BETA'./SIGMA',YY),[K,1,N0]);

            for h = 1:length(HH)
                LAMBDA00 = reshape((reshape(AA,[K^2,N])*WW(:,:,h))./sum(WW(:,:,h),1),[K,K,N0]);
                LAMBDA00 = LAMBDA00.*MASK;

                LAMBDA00_INV = pageinv((LAMBDA00+pagetranspose(LAMBDA00))./2);
                
                AAA = sum(WW(:,:,h),1)./(sum(WW(:,:,h),1)-WW(:,:,h));

                TTT = pagemtimes(LAMBDA00_INV,TT);
                WWW = reshape((((1-AAA)./AAA.*WW(:,:,h))./(AAA+(1-AAA).*reshape(sum(TT.*TTT,1),[N,N0])))',[1,N0,N]);
                TTT = permute(TTT,[1,3,2]);

                RR00_INV = - pagemtimes(WWW.*TTT,pagetranspose(TTT));

                LAMBDA00_INV = reshape(LAMBDA00_INV,[K^2,N0]);
                WWW = WW(:,:,h)./AAA;
                RR00_INV = RR00_INV + reshape(LAMBDA00_INV*WWW',[K,K,N]);
                RR00_INV = (RR00_INV+pagetranspose(RR00_INV))./2;

                ZZ2 = pageinv(RR00_INV+(BETA./sqrt(SIGMA))'*(BETA./sqrt(SIGMA)));

                RR00_INV = (RR00_INV+pagetranspose(RR00_INV))/2;
                ZZ2 = (ZZ2+pagetranspose(ZZ2))/2;

                if isinf(nu0)
                    LOGLIK0(h) = 0.5.*sum(ZZ1.*pagemtimes(ZZ2,ZZ1),"all") + 0.5.*sum(log(max(pagesvd(ZZ2,"vector"),0)),"all") + 0.5.*sum(log(max(pagesvd(RR00_INV,"vector"),0)),"all");
                else
                    ZZ3 = sum(YY'.*(YY./SIGMA)',2) - squeeze(sum(ZZ1.*pagemtimes(ZZ2,ZZ1),1));
                    LOGLIK0(h) = - (nu0+Q)./2.*sum(log(max(1+ZZ3./nu0,1e-320))) + 0.5.*sum(log(max(pagesvd(ZZ2,"vector"),1e-320)),"all") + 0.5.*sum(log(max(pagesvd(RR00_INV,"vector"),1e-320)),"all");
                end

                if ~isreal(LOGLIK0(h))
                    LOGLIK0(h) = -inf;
                end
            end
            [~,HH_DET] = max(LOGLIK0);
        end
    end

    AA = pagemtimes(ETA,pagetranspose(ETA)).*reshape(XI,[1,1,N]) + PSI;
    % AA = pagemtimes(ETA,pagetranspose(ETA)) + PSI;

    LAMBDA_NEW = reshape((reshape(AA,[K^2,N])*WW(:,:,HH_DET))./sum(WW(:,:,HH_DET),1),[K,K,N0]);
    LAMBDA_NEW = LAMBDA_NEW.*MASK;

    AA0 = sum(AA,3);
    CC0 = reshape(sum(pagemtimes(reshape(YY.*XI',[Q,1,N]),pagetranspose(ETA)),3)',[1,K,Q]);
    % CC0 = reshape(sum(pagemtimes(reshape(YY,[Q,1,N]),pagetranspose(ETA)),3)',[1,K,Q]);

    BETA = reshape(pagetranspose(pagemtimes(pageinv(AA0),pagetranspose(CC0))),[K,Q])';

    AA = sum(sum(pagemtimes(BETA,AA).*BETA,2),3) + sum(XI'.*YY.^2,2) - 2.*sum(sum(pagemtimes(BETA,ETA).*reshape(YY.*XI',[Q,1,N]),2),3);
    % AA = sum(sum(pagemtimes(BETA,AA).*BETA,2),3) + sum(YY.^2,2) - 2.*sum(sum(pagemtimes(BETA,ETA).*reshape(YY,[Q,1,N]),2),3);

    SIGMA = AA./N;

    LAMBDA = LAMBDA_NEW;
end


WW0 = - 0.5*((X0-XX1')./HH(HH_DET)).^2;
WW0 = WW0 - max(WW0,[],1);
WW0 = exp(WW0)./sum(exp(WW0),1);
WW1 = WW0';

% Log-likelihood:
AA = pagemtimes(ETA,pagetranspose(ETA)).*reshape(XI,[1,1,N]) + PSI;
% AA = pagemtimes(ETA,pagetranspose(ETA)) + PSI;
ZZ1 = reshape(pagemtimes(BETA'./SIGMA',YY1),[K,1,N1]);

LAMBDA = reshape((reshape(AA,[K^2,N])*WW(:,:,HH_DET))./sum(WW(:,:,HH_DET),1),[K,K,N0]);
LAMBDA = LAMBDA.*MASK;

LAMBDA_INV = pageinv((LAMBDA+pagetranspose(LAMBDA))./2);
RR_INV = reshape(reshape(LAMBDA_INV,[K^2,N0])*WW1',[K,K,N1]);
RR_INV = (RR_INV+pagetranspose(RR_INV))./2;

ZZ2 = pageinv(RR_INV+(BETA./sqrt(SIGMA))'*(BETA./sqrt(SIGMA)));

RR_INV = (RR_INV+pagetranspose(RR_INV))/2;
ZZ2 = (ZZ2+pagetranspose(ZZ2))/2;

if isinf(nu0)
    LOGLIK = 0.5.*sum(ZZ1.*pagemtimes(ZZ2,ZZ1),"all") + 0.5.*sum(log(max(pagesvd(ZZ2,"vector"),0)),"all") + 0.5.*sum(log(max(pagesvd(RR_INV,"vector"),0)),"all");
    LOGLIK = LOGLIK - 0.5.*sum((YY1./sqrt(SIGMA)).^2,"all") - 0.5.*N1.*sum(log(SIGMA)) - 0.5.*Q.*N1.*log(2*pi);
else
    ZZ3 = sum(YY1'.*(YY1./SIGMA)',2) - squeeze(sum(ZZ1.*pagemtimes(ZZ2,ZZ1),1));

    LOGLIK = - (nu0+Q)./2.*sum(log(max(1+ZZ3./nu0,1e-320))) + 0.5.*sum(log(max(pagesvd(ZZ2,"vector"),1e-320)),"all") + 0.5.*sum(log(max(pagesvd(RR_INV,"vector"),1e-320)),"all");
    LOGLIK = LOGLIK + N1.*(gammaln((nu0+Q)/2)-gammaln(nu0/2)-0.5.*Q.*log(nu0)-0.5.*Q.*log(pi)) - 0.5.*N1.*sum(log(SIGMA));
end


% save results:
reg.LAMBDA = LAMBDA;

data.XI = XI;

param.K = K;
param.BETA = BETA;
param.SIGMA = SIGMA;
param.LOGLIK = LOGLIK;

setting.BW = HH(HH_DET);

RESULTS.data = data;
RESULTS.param = param;
RESULTS.reg = reg;
RESULTS.setting = setting;


end
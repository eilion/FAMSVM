function [RESULTS,LOGLIK] = learnNFactors(data,param,reg,setting,HH,MODE_SITE,MODE_VAR,RESULTS)

max_iters = 500;

YY = data.Y;
YY = (YY-setting.Y_mean)./setting.Y_stdv;

[Q,P,N] = size(YY);

XX = data.X;

X0 = reg.D;
N0 = size(X0,1);

BETA_Q = normrnd(0,0.01,[Q,param.KQ]); % BQ = B
BETA_P = normrnd(0,0.01,[P,param.KP]); % BP = C
SIGMA = param.SIGMA;
PHI = param.PHI;

KQ = param.KQ; % KQ = K1
KP = param.KP; % KP = K2

K = KQ*KP; 


LAMBDA_Q = zeros(KQ,KQ,N0);
LAMBDA_P = zeros(KP,KP,N0);
for d = 1:N0
    LAMBDA_Q(:,:,d) = eye(KQ);
    LAMBDA_P(:,:,d) = eye(KP);
end


if strcmp(MODE_VAR,'unconstraint')
    MASK_Q = ones(KQ);
elseif strcmp(MODE_VAR,'diagonal')
    MASK_Q = eye(KQ);
end


if strcmp(MODE_SITE,'unconstraint')
    MASK_P = ones(KP);
elseif strcmp(MODE_SITE,'diagonal')
    MASK_P = eye(KP);
end

HH_DET_Q = length(HH);
HH_DET_P = length(HH);

WW = zeros(N,N0,length(HH));
for h = 1:length(HH)
    WW0 = - 0.5*((X0-XX')./HH(h)).^2;
    WW0 = WW0 - max(WW0,[],1);
    WW0 = exp(WW0)./sum(exp(WW0),1);
    WW(:,:,h) = WW0';
end


LAMBDA_P_INV = pageinv(LAMBDA_P);
RR_INV_P = reshape(reshape(LAMBDA_P_INV,[KP^2,N0])*WW(:,:,HH_DET_P)',[KP,KP,N]);

for r = 1:max_iters

    LAMBDA_Q_INV = pageinv((LAMBDA_Q+pagetranspose(LAMBDA_Q))./2);
    RR_INV_Q = reshape(reshape(LAMBDA_Q_INV,[KQ^2,N0])*WW(:,:,HH_DET_Q)',[KQ,KQ,N]);
    RR_INV_Q = (RR_INV_Q+pagetranspose(RR_INV_Q))./2;
    
    RR_INV = pagemkron(RR_INV_P,RR_INV_Q);

    TERM1 = (BETA_P./sqrt(PHI))'*(BETA_P./sqrt(PHI));
    TERM2 = (BETA_Q./sqrt(SIGMA))'*(BETA_Q./sqrt(SIGMA));

    PSI = pageinv(RR_INV+kron(TERM1,TERM2));
    PSI = (PSI+pagetranspose(PSI))./2;

    CC = reshape(pagemtimes((BETA_Q./SIGMA)',pagemtimes(YY,(BETA_P./PHI))),[K,1,N]);
    ETA = pagemtimes(PSI,CC);
    ETA = reshape(ETA,[setting.KQ,setting.KP,N]);

    % LAMBDA_P:
    AA_P = pagemtimes(pagetranspose(ETA),pagemtimes(RR_INV_Q,ETA));
    for i = 1:KP
        for j = 1:KP
            AA_P(i,j,:) = AA_P(i,j,:) + sum(sum(RR_INV_Q.*PSI((i-1)*KQ+1:i*KQ,(j-1)*KQ+1:j*KQ,:),2),1);
        end
    end
    
    if N0 > 1 && r > 1
        if rem(r,50) == 1
            BETA = kron(BETA_P,BETA_Q);
            SIG = kron(PHI,SIGMA);

            LOGLIK0 = zeros(length(HH),1);

            ZZ1 = reshape(pagemtimes(BETA'./SIG',reshape(YY,[P*Q,N])),[K,1,N0]);

            for h = 1:length(HH)
                VV1 = reshape(AA_P,[KP^2,N])*WW(:,:,h);
                VV2 = KQ.*sum(WW(:,:,h),1);

                VV1 = VV1 - reshape(AA_P,[KP^2,1,N]).*reshape(WW(:,:,h)',[1,N0,N]);
                VV2 = VV2 - KQ.*reshape(WW(:,:,h)',[1,N0,N]);

                LAMBDA00 = VV1./VV2;
                LAMBDA00 = reshape(LAMBDA00,[KP,KP,N0*N]);
                LAMBDA00 = LAMBDA00.*MASK_P;

                LAMBDA00_INV = pageinv((LAMBDA00+pagetranspose(LAMBDA00))./2);
                LAMBDA00_INV = reshape(LAMBDA00_INV,[KP^2,N0,N]);

                RR00_INV_P = reshape(sum(LAMBDA00_INV.*reshape(WW(:,:,h)',[1,N0,N]),2),[KP,KP,N]);
                RR00_INV = pagemkron(RR00_INV_P,RR_INV_Q);
                RR00_INV = (RR00_INV+pagetranspose(RR00_INV))./2;

                %{
                LAMBDA00 = reshape((reshape(AA_P,[KP^2,N])*WW(:,:,h))./(KQ.*sum(WW(:,:,h),1)),[KP,KP,N0]);
                LAMBDA00 = LAMBDA00.*MASK_P;

                LAMBDA00_INV = pageinv((LAMBDA00+pagetranspose(LAMBDA00))./2);
                RR00_INV_P = reshape(reshape(LAMBDA00_INV,[KP^2,N0])*WW1(:,:,h)',[KP,KP,N]);
                RR00_INV = pagemkron(RR00_INV_P,RR_INV_Q);
                %}

                ZZ2 = pageinv(RR00_INV+(BETA./sqrt(SIG))'*(BETA./sqrt(SIG)));

                LOGLIK0(h) = 0.5.*sum(ZZ1.*pagemtimes(ZZ2,ZZ1),"all") + 0.5.*sum(log(max(pageeig(ZZ2),0)),"all") + 0.5.*sum(log(max(pageeig(RR00_INV),0)),"all");
            end
            [~,HH_DET_P] = max(LOGLIK0);
        end
    end

    LAMBDA_P = reshape((reshape(AA_P,[KP^2,N])*WW(:,:,HH_DET_P))./(KQ.*sum(WW(:,:,HH_DET_P),1)),[KP,KP,N0]);
    LAMBDA_P = LAMBDA_P.*MASK_P;

    LAMBDA_P_INV = pageinv((LAMBDA_P+pagetranspose(LAMBDA_P))./2);
    RR_INV_P = reshape(reshape(LAMBDA_P_INV,[KP^2,N0])*WW(:,:,HH_DET_P)',[KP,KP,N]);
    RR_INV_P = (RR_INV_P+pagetranspose(RR_INV_P))./2;

    % LAMBDA_Q:
    AA_Q = pagemtimes(ETA,pagemtimes(RR_INV_P,pagetranspose(ETA)));
    for i = 1:KP
        for j = 1:KP
            AA_Q = AA_Q + RR_INV_P(i,j,:).*PSI((i-1)*KQ+1:i*KQ,(j-1)*KQ+1:j*KQ,:);
        end
    end

    if N0 > 1 && r > 1
        if rem(r,50) == 1
            BETA = kron(BETA_P,BETA_Q);
            SIG = kron(PHI,SIGMA);

            LOGLIK0 = zeros(length(HH),1);

            ZZ1 = reshape(pagemtimes(BETA'./SIG',reshape(YY,[P*Q,N])),[K,1,N0]);

            for h = 1:length(HH)

                VV1 = reshape(AA_Q,[KQ^2,N])*WW(:,:,h);
                VV2 = KP.*sum(WW(:,:,h),1);

                VV1 = VV1 - reshape(AA_Q,[KQ^2,1,N]).*reshape(WW(:,:,h)',[1,N0,N]);
                VV2 = VV2 - KP.*reshape(WW(:,:,h)',[1,N0,N]);

                LAMBDA00 = VV1./VV2;
                LAMBDA00 = reshape(LAMBDA00,[KQ,KQ,N0*N]);
                LAMBDA00 = LAMBDA00.*MASK_Q;

                LAMBDA00_INV = pageinv((LAMBDA00+pagetranspose(LAMBDA00))./2);
                LAMBDA00_INV = reshape(LAMBDA00_INV,[KQ^2,N0,N]);

                RR00_INV_Q = reshape(sum(LAMBDA00_INV.*reshape(WW(:,:,h)',[1,N0,N]),2),[KQ,KQ,N]);
                RR00_INV = pagemkron(RR_INV_P,RR00_INV_Q);
                RR00_INV = (RR00_INV+pagetranspose(RR00_INV))./2;

                %{
                LAMBDA00 = reshape((reshape(AA_Q,[KQ^2,N])*WW(:,:,h))./(KP.*sum(WW(:,:,h),1)),[KQ,KQ,N0]);
                LAMBDA00 = LAMBDA00.*MASK_Q;

                LAMBDA00_INV = pageinv((LAMBDA00+pagetranspose(LAMBDA00))./2);
                RR00_INV_Q = reshape(reshape(LAMBDA00_INV,[KQ^2,N0])*WW1(:,:,h)',[KQ,KQ,N]);
                RR00_INV = pagemkron(RR_INV_P,RR00_INV_Q);
                %}

                ZZ2 = pageinv(RR00_INV+(BETA./sqrt(SIG))'*(BETA./sqrt(SIG)));

                LOGLIK0(h) = 0.5.*sum(ZZ1.*pagemtimes(ZZ2,ZZ1),"all") + 0.5.*sum(log(max(pageeig(ZZ2),0)),"all") + 0.5.*sum(log(max(pageeig(RR00_INV),0)),"all");
            end
            [~,HH_DET_Q] = max(LOGLIK0);
        end
    end

    LAMBDA_Q = reshape((reshape(AA_Q,[KQ^2,N])*WW(:,:,HH_DET_Q))./(KP.*sum(WW(:,:,HH_DET_Q),1)),[KQ,KQ,N0]);
    LAMBDA_Q = LAMBDA_Q.*MASK_Q;


    PSI = sum(PSI,3);

    % PHI:
    TERM2 = (BETA_Q./sqrt(SIGMA))'*(BETA_Q./sqrt(SIGMA));
    AA0 = zeros(KP,KP);
    for i = 1:KP
        for j = 1:KP
            AA0(i,j) = sum(TERM2.*PSI((i-1)*KQ+1:i*KQ,(j-1)*KQ+1:j*KQ),"all");
        end
    end

    CC0 = (YY-pagemtimes(BETA_Q,pagemtimes(ETA,BETA_P')))./sqrt(SIGMA);
    PHI = reshape(sum(sum(CC0.^2,1),3),[P,1])./(Q*N) + sum((BETA_P*AA0).*BETA_P,2)./(Q*N);

    % SIGMA:
    TERM1 = (BETA_P./sqrt(PHI))'*(BETA_P./sqrt(PHI));
    AA0 = zeros(KQ,KQ);
    for i = 1:KP
        for j = 1:KP
            AA0 = AA0 + TERM1(i,j).*PSI((i-1)*KQ+1:i*KQ,(j-1)*KQ+1:j*KQ);
        end
    end

    CC0 = pagetranspose(YY-pagemtimes(BETA_Q,pagemtimes(ETA,BETA_P')))./sqrt(PHI);
    SIGMA = reshape(sum(sum(CC0.^2,1),3),[Q,1])./(P*N) + sum((BETA_Q*AA0).*BETA_Q,2)./(P*N);

    % BETA_P:
    TERM2 = (BETA_Q./sqrt(SIGMA))'*(BETA_Q./sqrt(SIGMA));
    AA0 = zeros(KP,KP);
    for i = 1:KP
        for j = 1:KP
            AA0(i,j) = sum(TERM2.*PSI((i-1)*KQ+1:i*KQ,(j-1)*KQ+1:j*KQ),"all");
        end
    end
    BB0 = sum(pagemtimes(pagetranspose(YY./SIGMA),pagemtimes(BETA_Q,ETA)),3);
    CC0 = AA0 + sum(pagemtimes(pagetranspose(ETA),pagemtimes(TERM2,ETA)),3);

    BETA_P = (CC0\BB0')';

    % BETA_Q:
    TERM1 = (BETA_P./sqrt(PHI))'*(BETA_P./sqrt(PHI));
    AA0 = zeros(KQ,KQ);
    for i = 1:KP
        for j = 1:KP
            AA0 = AA0 + TERM1(i,j).*PSI((i-1)*KQ+1:i*KQ,(j-1)*KQ+1:j*KQ);
        end
    end
    BB0 = sum(pagemtimes(YY,pagemtimes((BETA_P./PHI),pagetranspose(ETA))),3);
    CC0 = AA0 + sum(pagemtimes(ETA,pagemtimes(TERM1,pagetranspose(ETA))),3);

    BETA_Q = (CC0\BB0')';
end


% Log-likelihood:
TERM1 = (BETA_P./sqrt(PHI))'*(BETA_P./sqrt(PHI));
TERM2 = (BETA_Q./sqrt(SIGMA))'*(BETA_Q./sqrt(SIGMA));
RR_INV = (RR_INV+pagetranspose(RR_INV))./2;

PSI = pageinv(RR_INV+kron(TERM1,TERM2));

CC = reshape(pagemtimes((BETA_Q./SIGMA)',pagemtimes(YY,(BETA_P./PHI))),[K,1,N]);
ETA = pagemtimes(PSI,CC);
ETA = reshape(ETA,[setting.KQ,setting.KP,N]);

AA_P = pagemtimes(pagetranspose(ETA),pagemtimes(RR_INV_Q,ETA));
for i = 1:KP
    for j = 1:KP
        AA_P(i,j,:) = AA_P(i,j,:) + sum(sum(RR_INV_Q.*PSI((i-1)*KQ+1:i*KQ,(j-1)*KQ+1:j*KQ,:),2),1);
    end
end

LAMBDA_P = reshape((reshape(AA_P,[KP^2,N])*WW(:,:,HH_DET_P))./(KQ.*sum(WW(:,:,HH_DET_P),1)),[KP,KP,N0]);
LAMBDA_P = LAMBDA_P.*MASK_P;

LAMBDA_P_INV = pageinv((LAMBDA_P+pagetranspose(LAMBDA_P))./2);
RR_INV_P = reshape(reshape(LAMBDA_P_INV,[KP^2,N0])*WW(:,:,HH_DET_P)',[KP,KP,N]);
RR_INV_P = (RR_INV_P+pagetranspose(RR_INV_P))./2;

AA_Q = pagemtimes(ETA,pagemtimes(RR_INV_P,pagetranspose(ETA)));
for i = 1:KP
    for j = 1:KP
        AA_Q = AA_Q + RR_INV_P(i,j,:).*PSI((i-1)*KQ+1:i*KQ,(j-1)*KQ+1:j*KQ,:);
    end
end

LAMBDA_Q = reshape((reshape(AA_Q,[KQ^2,N])*WW(:,:,HH_DET_Q))./(KP.*sum(WW(:,:,HH_DET_Q),1)),[KQ,KQ,N0]);
LAMBDA_Q = LAMBDA_Q.*MASK_Q;

LAMBDA_Q_INV = pageinv((LAMBDA_Q+pagetranspose(LAMBDA_Q))./2);
RR_INV_Q = reshape(reshape(LAMBDA_Q_INV,[KQ^2,N0])*WW(:,:,HH_DET_Q)',[KQ,KQ,N]);
RR_INV_Q = (RR_INV_Q+pagetranspose(RR_INV_Q))./2;

RR_INV = pagemkron(RR_INV_P,RR_INV_Q);
RR_INV = (RR_INV+pagetranspose(RR_INV))./2;

BETA = kron(BETA_P,BETA_Q);
SIG = kron(PHI,SIGMA);

ZZ1 = reshape(pagemtimes(BETA'./SIG',reshape(YY,[P*Q,N])),[K,1,N]);
ZZ2 = pageinv(RR_INV+(BETA./sqrt(SIG))'*(BETA./sqrt(SIG)));

LOGLIK = 0.5.*sum(ZZ1.*pagemtimes(ZZ2,ZZ1),"all") + 0.5.*sum(log(max(pageeig(ZZ2),0)),"all") + 0.5.*sum(log(max(pageeig(RR_INV),0)),"all");
LOGLIK = LOGLIK - 0.5.*sum((reshape(YY,[P*Q,N])./sqrt(SIG)).^2,"all") - 0.5.*N.*sum(log(SIG)) - 0.5.*Q.*N.*log(2*pi);


% save results:
reg.LAMBDA_Q = LAMBDA_Q;
reg.LAMBDA_P = LAMBDA_P;

param.BETA_Q = BETA_Q;
param.BETA_P = BETA_P;
param.SIGMA = SIGMA;
param.PHI = PHI;
param.LOGLIK = LOGLIK;

setting.BW_Q = HH(HH_DET_Q);
setting.BW_P = HH(HH_DET_P);

RESULTS.data = data;
RESULTS.param = param;
RESULTS.reg = reg;
RESULTS.setting = setting;


end
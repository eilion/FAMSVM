function [param,reg] = getIdentification(param,reg,MODE_SITE,MODE_VAR)

LAMBDA_Q = reg.LAMBDA_Q;
LAMBDA_P = reg.LAMBDA_P;

BETA_Q = param.BETA_Q;
BETA_P = param.BETA_P;


tau_Q = param.KQ;
tau_P = param.KP;

[Q,KQ] = size(BETA_Q);
[P,KP] = size(BETA_P);


if strcmp(MODE_SITE,'unconstraint')
    [VV_P,DD_P] = eig(BETA_P'*BETA_P);    

    ZZ_P = VV_P.*sqrt(diag(DD_P))';

    LAMBDA_P = pagemtimes(pagemtimes(ZZ_P',LAMBDA_P),ZZ_P);

    BETA_P = (BETA_P*VV_P)./sqrt(diag(DD_P))';

    max_iters = 10000;

    beta1 = 0.9;
    beta2 = 0.999;
    epsilon = 1e-8;
    gamma0 = 1e-3;

    Mw_GAMMA_P = zeros(KP);
    Vw_GAMMA_P = zeros(KP);

    GAMMA_P = normrnd(0,0.001,[KP,KP]);
    
    ALPHA_P = sqrt(KQ).*GAMMA_P./sqrt(sum(GAMMA_P.^2,"all"));


    for r = 1:max_iters
        BB_P = BETA_P*ALPHA_P;

        EE_P = zeros(P,KP);
        EE_P(BB_P>0) = 1;
        EE_P(BB_P<0) = - 1;

        AA_P = zeros(KP);
        for k = 1:KP
            AA_P(:,k) = - sum(EE_P(:,k).*BETA_P,1)';
        end

        AA_P = AA_P + tau_P./KP.*(ALPHA_P\eye(KP))';

        CC_P = sum(AA_P.*ALPHA_P,"all");

        GF_P = sqrt(sum(GAMMA_P.^2,"all"));

        PDEV_P = sqrt(KP)./GF_P.*AA_P - 1./sqrt(KP)./GF_P.*ALPHA_P.*CC_P;

        Mw_GAMMA_P = beta1*Mw_GAMMA_P - (1-beta1)*PDEV_P;
        Vw_GAMMA_P = beta2*Vw_GAMMA_P + (1-beta2)*PDEV_P.*PDEV_P;

        GAMMA_P = GAMMA_P - (gamma0*sqrt(1-beta2^r)/(1-beta1^r)).*Mw_GAMMA_P./(sqrt(Vw_GAMMA_P)+epsilon);
        ALPHA_P = sqrt(KP).*GAMMA_P./sqrt(sum(GAMMA_P.^2,"all"));

        if rem(r,200) == 0
            BB_P = BETA_P*ALPHA_P;
            BB_P = eig(BB_P'*BB_P);
            if 2*min(BB_P) < max(BB_P)
                tau_P = tau_P + param.KP;
            end
        end
    end

    BETA_P = BETA_P*ALPHA_P;

    ALPHA_INV_P = ALPHA_P\eye(KP);

    LAMBDA_P = pagemtimes(pagemtimes(ALPHA_INV_P,LAMBDA_P),ALPHA_INV_P');

    ZZ = ones(1,KP);
    ID0 = (max(BETA_P)<max(-BETA_P));
    ZZ(ID0) = - ZZ(ID0);
    BETA_P = BETA_P./ZZ;
    ZZ_P = diag(ZZ);

    LAMBDA_P = pagemtimes(pagemtimes(ZZ_P,LAMBDA_P),ZZ_P);

elseif strcmp(MODE_SITE,'diagonal')

    ID0 = (max(BETA_P)<max(-BETA_P));
    ZZ = sqrt(sum(BETA_P.^2,1));
    ZZ(ID0) = - ZZ(ID0);
    BETA_P = BETA_P./ZZ;
    ZZ = diag(ZZ);
    LAMBDA_P = pagemtimes(pagemtimes(ZZ,LAMBDA_P),ZZ);
end



if strcmp(MODE_VAR,'unconstraint')
    [VV_Q,DD_Q] = eig(BETA_Q'*BETA_Q); 

    ZZ_Q = VV_Q.*sqrt(diag(DD_Q))';

    LAMBDA_Q = pagemtimes(pagemtimes(ZZ_Q',LAMBDA_Q),ZZ_Q);

    BETA_Q = (BETA_Q*VV_Q)./sqrt(diag(DD_Q))';

    max_iters = 10000;

    beta1 = 0.9;
    beta2 = 0.999;
    epsilon = 1e-8;
    gamma0 = 1e-3;

    Mw_GAMMA_Q = zeros(KQ);
    Vw_GAMMA_Q = zeros(KQ);

    GAMMA_Q = normrnd(0,0.001,[KQ,KQ]);
    
    ALPHA_Q = sqrt(KQ).*GAMMA_Q./sqrt(sum(GAMMA_Q.^2,"all"));


    for r = 1:max_iters
        BB_Q = BETA_Q*ALPHA_Q;

        EE_Q = zeros(Q,KQ);
        EE_Q(BB_Q>0) = 1;
        EE_Q(BB_Q<0) = - 1;

        AA_Q = zeros(KQ);
        for k = 1:KQ
            AA_Q(:,k) = - sum(EE_Q(:,k).*BETA_Q,1)';
        end

        AA_Q = AA_Q + tau_Q./KQ.*(ALPHA_Q\eye(KQ))';

        CC_Q = sum(AA_Q.*ALPHA_Q,"all");

        GF_Q = sqrt(sum(GAMMA_Q.^2,"all"));

        PDEV_Q = sqrt(KQ)./GF_Q.*AA_Q - 1./sqrt(KQ)./GF_Q.*ALPHA_Q.*CC_Q;

        Mw_GAMMA_Q = beta1*Mw_GAMMA_Q - (1-beta1)*PDEV_Q;
        Vw_GAMMA_Q = beta2*Vw_GAMMA_Q + (1-beta2)*PDEV_Q.*PDEV_Q;

        GAMMA_Q = GAMMA_Q - (gamma0*sqrt(1-beta2^r)/(1-beta1^r)).*Mw_GAMMA_Q./(sqrt(Vw_GAMMA_Q)+epsilon);
        ALPHA_Q = sqrt(KQ).*GAMMA_Q./sqrt(sum(GAMMA_Q.^2,"all"));

        if rem(r,200) == 0
            BB_Q = BETA_Q*ALPHA_Q;
            BB_Q = eig(BB_Q'*BB_Q);
            if 2*min(BB_Q) < max(BB_Q)
                tau_Q = tau_Q + param.KQ;
            end
        end
    end

    BETA_Q = BETA_Q*ALPHA_Q;

    ALPHA_INV_Q = ALPHA_Q\eye(KQ);

    LAMBDA_Q = pagemtimes(pagemtimes(ALPHA_INV_Q,LAMBDA_Q),ALPHA_INV_Q');

    ZZ = ones(1,KQ);
    ID0 = (max(BETA_Q)<max(-BETA_Q));
    ZZ(ID0) = - ZZ(ID0);
    BETA_Q = BETA_Q./ZZ;
    ZZ_Q = diag(ZZ);

    LAMBDA_Q = pagemtimes(pagemtimes(ZZ_Q,LAMBDA_Q),ZZ_Q);

elseif strcmp(MODE_VAR,'diagonal')
    
    ID0 = (max(BETA_Q)<max(-BETA_Q));
    ZZ = sqrt(sum(BETA_Q.^2,1));
    ZZ(ID0) = - ZZ(ID0);
    BETA_Q = BETA_Q./ZZ;
    ZZ = diag(ZZ);
    LAMBDA_Q = pagemtimes(pagemtimes(ZZ,LAMBDA_Q),ZZ);
end




reg.LAMBDA_Q = LAMBDA_Q;
reg.LAMBDA_P = LAMBDA_P;

param.BETA_Q = BETA_Q;
param.BETA_P = BETA_P;


end
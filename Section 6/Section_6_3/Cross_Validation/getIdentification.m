function [param,reg] = getIdentification(param,reg,MODE)

LAMBDA = reg.LAMBDA;
BETA = param.BETA;


tau = param.K;

[Q,K] = size(BETA);

if strcmp(MODE,'unconstraint')
    [VV,DD] = eig(BETA'*BETA);
    ZZ = VV.*sqrt(diag(DD))';
    LAMBDA = pagemtimes(pagemtimes(ZZ',LAMBDA),ZZ);
    BETA = (BETA*VV)./sqrt(diag(DD))';

    max_iters = 10000;

    beta1 = 0.9;
    beta2 = 0.999;
    epsilon = 1e-8;
    gamma0 = 1e-3;

    Mw_GAMMA = zeros(K);
    Vw_GAMMA = zeros(K);

    GAMMA = normrnd(0,0.001,[K,K]);
    % ALPHA = GAMMA./sqrt(sum(GAMMA.^2,1));
    ALPHA = sqrt(K).*GAMMA./sqrt(sum(GAMMA.^2,"all"));

    TRACK = zeros(max_iters,1);

    for r = 1:max_iters
        BB = BETA*ALPHA;
        TRACK(r) = sum(abs(BB),"all");

        EE = zeros(Q,K);
        EE(BB>0) = 1;
        EE(BB<0) = - 1;

        AA = zeros(K);
        for k = 1:K
            AA(:,k) = - sum(EE(:,k).*BETA,1)';
        end

        AA = AA + tau./K.*(ALPHA\eye(K))';

        CC = sum(AA.*ALPHA,"all");
        GF = sqrt(sum(GAMMA.^2,"all"));

        PDEV = sqrt(K)./GF.*AA - 1./sqrt(K)./GF.*ALPHA.*CC;


        %{
        CC = sum(AA.*ALPHA,1);
        GF = sqrt(sum(GAMMA.^2,1));

        PDEV = AA./GF - ALPHA./GF.*CC;
        %}

        Mw_GAMMA = beta1*Mw_GAMMA - (1-beta1)*PDEV;
        Vw_GAMMA = beta2*Vw_GAMMA + (1-beta2)*PDEV.*PDEV;

        GAMMA = GAMMA - (gamma0*sqrt(1-beta2^r)/(1-beta1^r)).*Mw_GAMMA./(sqrt(Vw_GAMMA)+epsilon);
        % ALPHA = GAMMA./sqrt(sum(GAMMA.^2,1));
        ALPHA = sqrt(K).*GAMMA./sqrt(sum(GAMMA.^2,"all"));

        if rem(r,200) == 0
            BB = BETA*ALPHA;
            BB = eig(BB'*BB);
            if 2*min(BB) < max(BB)
                tau = tau + param.K;
            end
        end
    end

    BETA = BETA*ALPHA;
    ALPHA_INV = ALPHA\eye(K);

    LAMBDA = pagemtimes(pagemtimes(ALPHA_INV,LAMBDA),ALPHA_INV');

    ZZ = ones(1,K);
    ID0 = (max(BETA)<max(-BETA));
    ZZ(ID0) = - ZZ(ID0);
    BETA = BETA./ZZ;
    ZZ = diag(ZZ);
    LAMBDA = pagemtimes(pagemtimes(ZZ,LAMBDA),ZZ);
elseif strcmp(MODE,'diagonal')
    ID0 = (max(BETA)<max(-BETA));
    ZZ = sqrt(sum(BETA.^2,1));
    ZZ(ID0) = - ZZ(ID0);
    BETA = BETA./ZZ;
    ZZ = diag(ZZ);
    LAMBDA = pagemtimes(pagemtimes(ZZ,LAMBDA),ZZ);
end


reg.LAMBDA = LAMBDA;
param.BETA = BETA;



end
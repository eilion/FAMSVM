function [output] = getKCPTest0(X,w,Kmax,P,alpha)

Y = RunningCorrelations(X,w);

GK = sum(Y.^2,2) + sum(Y.^2,2)' - 2.*(Y*Y');
h2 = median(GK(GK>0));

Robs = zeros(Kmax+1,1);
cpsObs = cell(Kmax+1,1);

for K = 0:Kmax
    [Robs(K+1), cpsObs{K+1}] = KCP_MinVariance_DP0(Y,h2,K);
    cpsObs{K+1} = cpsObs{K+1} + ceil((w-1)/2);
end

varObs  = Robs(1);
dropObs = max(Robs(1:end-1) - Robs(2:end));

varPerm  = zeros(P,1);
dropPerm = zeros(P,1);

for p = 1:P
    permIdx = randperm(size(X,2));
    Xp = X(:,permIdx,:);
    Yp = RunningCorrelations(Xp,w);

    Rp = zeros(Kmax+1,1);
    for K = 0:Kmax
        Rp(K+1) = KCP_MinVariance_DP0(Yp,h2,K);
    end
    varPerm(p)  = Rp(1);
    dropPerm(p) = max(Rp(1:end-1)-Rp(2:end));
end

alphaEach = alpha/2;
pVar  = sum(varPerm>=varObs)/P;
pDrop = sum(dropPerm>=dropObs)/P;

reject = (pVar<alphaEach)||(pDrop<alphaEach);

output.method    = "KCP_Permutation_DP";
output.Rcurve    = Robs;
output.changePts = cpsObs;
output.varObs    = varObs;  
output.pVar  = pVar;
output.dropObs   = dropObs; 
output.pDrop = pDrop;
output.reject    = reject;


end
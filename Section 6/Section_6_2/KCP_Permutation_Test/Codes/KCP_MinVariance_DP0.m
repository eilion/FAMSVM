function [Rmin, cps] = KCP_MinVariance_DP0(Y,h2,K)

T = size(Y,1);

GK = sum(Y.^2,2) + sum(Y.^2,2)' - 2.*(Y*Y');
GK = exp(-GK/(2*h2));

cost = SegmentCostMatrix0(Y,GK);

dp = inf(K+2,T+1);
arg = zeros(K+2,T+1);
dp(1,1) = 0;

for t = 1:T
    dp(1,t+1) = cost(1,t);
end

for seg = 2:(K+1)
    for t = seg:T
        bestVal = inf;
        bestS = -1;

        for s = (seg-1):t
            val = dp(seg-1,s) + cost(s,t);
            if val < bestVal
                bestVal = val;
                bestS = s;
            end
        end
        dp(seg,t+1) = bestVal;
        arg(seg,t+1) = bestS;
    end
end

SSE = dp(K+1,T+1);
Rmin = SSE/T;

cps = zeros(K,1);
t = T + 1;
for seg = (K+1):-1:2
    s = arg(seg,t);
    cp = s - 1;
    cps(seg-1) = cp;
    t = s;
end


end
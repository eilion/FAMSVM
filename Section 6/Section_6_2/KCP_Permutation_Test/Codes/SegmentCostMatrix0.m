function [cost] = SegmentCostMatrix0(Y,GK)

T = size(Y,1);

cost = zeros(T,T);
for t = 1:T
    for s = t+1:T
        cost(t,s) = (s-t) - sum(GK(t+1:s,t+1:s),"all")/(s-t);
    end
end


end
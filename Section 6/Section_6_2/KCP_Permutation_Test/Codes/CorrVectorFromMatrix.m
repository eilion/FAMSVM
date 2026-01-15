function [p] = CorrVectorFromMatrix(C)

V = size(C,1);
idx = find(triu(true(V,V),1));
p = C(idx);


end
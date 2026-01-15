function [ARRAY] = pagemkron(ARRAY_1,ARRAY_2)

[P1,Q1,~] = size(ARRAY_1);
[P2,Q2,~] = size(ARRAY_2);

ARRAY = repelem(ARRAY_1,P2,Q2).*repmat(ARRAY_2,[P1,Q1]);


end
function Y = RunningCorrelations(X,w)

[T,N,V] = size(X);

L = N - w + 1;
M = V*(V-1)/2;
Y = zeros(L,M);

for ll = 1:L
    C = corrcoef(reshape(X(:,ll:ll+w-1,:),[T*w,V]));
    Y(ll,:) = CorrVectorFromMatrix(C);
end


end
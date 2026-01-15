addpath('Codes/');

inputFile = 'CCDS';

B = 1000;         % bootstrap samples
alpha = 0.05;

Wmax = 30;
Kmax = 10;

data = load(['Inputs/',inputFile,'.mat']);
data = data.DATA;

KCPTests = struct('window_size',cell(Wmax,1),'pVar',cell(Wmax,1),'pDrop',cell(Wmax,1),'isReject',cell(Wmax,1));

for w = 1:Wmax
    KCPTests(w).window_size = w;
    output = getKCPTest0(data,w,Kmax,B,alpha);
    KCPTests(w).pVar = output.pVar;
    KCPTests(w).pDrop = output.pDrop;
    KCPTests(w).isReject = output.reject;
    if output.reject == 1
        disp(['KCP Permutation Test for window size = ',num2str(w),' is done. pVar = ',num2str(output.pVar),' and pDrop = ',num2str(output.pDrop),'. It is rejected.']);
    elseif output.reject == 0
        disp(['KCP Permutation Test for window size = ',num2str(w),' is done. pVar = ',num2str(output.pVar),' and pDrop = ',num2str(output.pDrop),'. It is not rejected.']);
    end
end

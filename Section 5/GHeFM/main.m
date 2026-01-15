addpath('Codes/');

% MODE = 'diagonal';
MODE = 'unconstraint';

% VAR = 'homoscedastic';
VAR = 'heteroscedastic';

CAT = 'Simulation_T';
VV = [3,4,5];
SS = [0.125,0.25,0.5,1];

for m = 1:length(VV)
    for n = 1:length(SS)
        inputFile = [CAT,'_',num2str(VV(m)),'_',num2str(SS(n))];
        outputFile = STO_VOL(inputFile,MODE,VAR);

        [SCORE,LOGLIK,KK] = detNumFactors(outputFile);
        CrossValidation(inputFile,outputFile);
    end
end




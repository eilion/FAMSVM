% MODE = 'diagonal';
MODE = 'unconstraint';

VAR = 'homoscedastic';
% VAR = 'heteroscedastic';

nFactors = 34;

inputFile = 'SP100';
outputFile = STO_VOL(inputFile,MODE,VAR,nFactors);



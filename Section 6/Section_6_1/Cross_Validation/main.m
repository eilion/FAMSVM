addpath('Codes/');

% MODE = 'diagonal';
MODE = 'unconstraint';

% VAR = 'homoscedastic';
VAR = 'heteroscedastic';

inputFile = 'AIRPORT_FULL';
outputFile = STO_VOL(inputFile,MODE,VAR);

detNumFactors(outputFile);
LOGLIK_StoFA = CrossValidation(inputFile,outputFile);



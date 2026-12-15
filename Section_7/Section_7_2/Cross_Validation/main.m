addpath('Codes/');

% MODE = 'diagonal';
MODE = 'unconstraint';

% VAR = 'homoscedastic';
VAR = 'heteroscedastic';

inputFile = 'SP100';
outputFile = STO_VOL(inputFile,MODE,VAR);


LOGLIK_StoFA = CrossValidation(outputFile);


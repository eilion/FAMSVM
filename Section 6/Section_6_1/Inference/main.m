addpath('Codes/');

% MODE = 'diagonal';
MODE = 'unconstraint';

% VAR = 'homoscedastic';
VAR = 'heteroscedastic';

nFactors = 19;

inputFile = 'AIRPORT_FULL';
outputFile = STO_VOL(inputFile,MODE,VAR,nFactors);


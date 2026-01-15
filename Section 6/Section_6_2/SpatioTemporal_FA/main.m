addpath('Codes/');

% MODE_SITE = 'diagonal';
MODE_SITE = 'unconstraint';

% MODE_VAR = 'diagonal';
MODE_VAR = 'unconstraint';

% VAR = 'homoscedastic';
VAR = 'heteroscedastic';

inputFile = 'CCDS';
nFactors_SITE = 4;
nFactors_VAR = 8;

outputFile = STO_VOL(inputFile,MODE_SITE,MODE_VAR,VAR,nFactors_SITE,nFactors_VAR);
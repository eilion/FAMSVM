addpath('Codes/');

% MODE = 'diagonal';
MODE = 'unconstraint';

% VAR = 'homoscedastic';
VAR = 'heteroscedastic';

nFactors = 83;

inputFile = 'OISST_Anomaly_Week_2017_2026';
outputFile = STO_VOL(inputFile,MODE,VAR,nFactors);


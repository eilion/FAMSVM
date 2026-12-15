addpath('Codes/');

% MODE = 'diagonal';
MODE = 'unconstraint';

% VAR = 'homoscedastic';
VAR = 'heteroscedastic';

inputFile = 'OISST_Anomaly_Week_2012_2026';
outputFile = STO_VOL(inputFile,MODE,VAR,12);

CrossValidation(outputFile);


function [outputFile] = STO_VOL(inputFile,MODE,VAR,nFactors)

addpath('Codes/');

disp('-----------------------------------------------------------------');
disp('## This is a stochastic volatility estimation algorithm.');
disp(['#  The input file is ',inputFile,'.']);
disp(['   Covariances are ',MODE,' and ',VAR,'.']);

% Load setting:
disp('#  Loading settings...');
setting = getSetting(inputFile,nFactors);

disp(['   The degree of freedom is ',num2str(setting.nu),'.']);

% Load data:
disp('   Loading data...');
[data,param,reg,HH,setting] = getData(inputFile,setting,VAR);

nTrials = 6;

RESULTS = struct('data',cell(nTrials,1),'param',cell(nTrials,1),'reg',cell(nTrials,1),'setting',cell(nTrials,1));
LOGLIKS = zeros(nTrials,1);

parfor m = 1:nTrials
    [RESULTS(m),LOGLIKS(m)] = learnNFactors(data,param,reg,setting,HH,MODE,RESULTS(m));
end

[~,AMAX] = max(LOGLIKS);
data = RESULTS(AMAX).data;
param = RESULTS(AMAX).param;
reg = RESULTS(AMAX).reg;
setting = RESULTS(AMAX).setting;

[param,reg] = getIdentification(param,reg,MODE);
outputFile = saveResults(inputFile,data,param,reg,setting,MODE,VAR);
disp(['   BW is ',num2str(setting.BW),'.']);

disp(['## Results are saved in the folder Outputs/',outputFile,'/.']);
disp('-----------------------------------------------------------------');


end
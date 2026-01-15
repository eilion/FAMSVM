function [outputFile] = STO_VOL(inputFile,MODE,VAR,nFactors)

disp('-----------------------------------------------------------------');
disp('## This is a stochastic volatility estimation algorithm (Gaussian).');
disp(['#  The input file is ',inputFile,'.']);
disp(['   Covariances are ',MODE,' and ',VAR,'.']);

% Load setting:
disp('#  Loading settings...');
setting = getSetting(inputFile);

outputFile = saveSettings(inputFile,MODE,VAR);

% Load data:
disp('   Loading data...');
[data,param,reg,HH,setting] = getData(inputFile,setting,VAR);

nTrials = 6;

RESULTS = struct('data',cell(nTrials,1),'param',cell(nTrials,1),'reg',cell(nTrials,1),'setting',cell(nTrials,1));
LOGLIKS = zeros(nTrials,1);

parfor m = 1:nTrials
    [RESULTS(m),LOGLIKS(m)] = learnNFactors(data,param,reg,setting,HH,nFactors,MODE,RESULTS(m));
end

[~,AMAX] = max(LOGLIKS);
data = RESULTS(AMAX).data;
param = RESULTS(AMAX).param;
reg = RESULTS(AMAX).reg;
setting = RESULTS(AMAX).setting;

[param,reg] = getIdentification(param,reg,MODE);
saveResults(outputFile,data,param,reg,setting,nFactors);
disp(['   The score of factor ',num2str(nFactors),' is ',num2str(param.LOGLIK),'. BW is ',num2str(setting.BW)]);

disp(['## Results are saved in the folder Outputs/',outputFile,'/.']);
disp('-----------------------------------------------------------------');


end
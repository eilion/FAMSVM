function [outputFile] = STO_VOL(inputFile,MODE_SITE,MODE_VAR,VAR,nFactors_SITE,nFactors_VAR)

disp('-----------------------------------------------------------------');
disp('## This is a stochastic volatility estimation algorithm (Gaussian).');
disp(['#  The input file is ',inputFile,'.']);
disp(['   Covariances are ',MODE_SITE,' for sites, ',MODE_VAR,' for variables, and ',VAR,'.']);
disp(['   Number of spatial factors is ',num2str(nFactors_SITE),'.']);
disp(['   Number of variable factors is ',num2str(nFactors_VAR),'.']);

% Load setting:
disp('#  Loading settings...');
setting = getSetting(inputFile,nFactors_SITE,nFactors_VAR);

% Load data:
disp('   Loading data...');
[data,param,reg,HH,setting] = getData(inputFile,setting,VAR);
disp('   Computing scores for candidate numbers of factors...');

nTrials = 6;

RESULTS = struct('data',cell(nTrials,1),'param',cell(nTrials,1),'reg',cell(nTrials,1),'setting',cell(nTrials,1));
LOGLIKS = zeros(nTrials,1);

parfor m = 1:nTrials
    [RESULTS(m),LOGLIKS(m)] = learnNFactors(data,param,reg,setting,HH,MODE_SITE,MODE_VAR,RESULTS(m));
end

[~,AMAX] = max(LOGLIKS);
data = RESULTS(AMAX).data;
param = RESULTS(AMAX).param;
reg = RESULTS(AMAX).reg;
setting = RESULTS(AMAX).setting;

[param,reg] = getIdentification(param,reg,MODE_SITE,MODE_VAR);
outputFile = saveResults(inputFile,MODE_SITE,MODE_VAR,VAR,data,param,reg,setting);
disp(['   The score is ',num2str(param.LOGLIK),'. BW_Q is ',num2str(setting.BW_Q),' and BW_P is ',num2str(setting.BW_P),'.']);


disp(['## Results are saved in the folder Outputs/',outputFile,'/.']);
disp('-----------------------------------------------------------------');


end
function [outputFile] = STO_VOL(inputFile,MODE,VAR,nTrials)

disp('-----------------------------------------------------------------');
disp('## This is a stochastic volatility estimation algorithm.');
disp(['#  The input file is ',inputFile,'.']);
disp(['   Covariances are ',MODE,' and ',VAR,'.']);

% Load setting:
disp('#  Loading settings...');
[setting,ID] = getSetting(inputFile);

disp(['   We will have ',num2str(size(ID,2)),' CV trials.']);
disp(['   Each trial has ',num2str(size(ID,1)),' missing values.']);
disp(['   degree of freedom is ',num2str(setting.nu),'.']);

outputFile = saveSettings(inputFile,ID,MODE,VAR);

for rr = 1:size(ID,2)
    disp(['#  Trial ',num2str(rr),':']);
    % Load data:
    disp('   Loading data...');
    [data,param,reg,HH,setting] = getData(inputFile,setting,VAR,ID(:,rr));

    disp('   Computing scores for candidate numbers of factors...');
    for k = 20:setting.KK
        RESULTS = struct('data',cell(nTrials,1),'param',cell(nTrials,1),'reg',cell(nTrials,1),'setting',cell(nTrials,1));
        LOGLIKS = zeros(nTrials,1);

        for m = 1:nTrials
            [RESULTS(m),LOGLIKS(m)] = learnNFactors(data,param,reg,setting,HH,k,MODE,RESULTS(m));
        end

        [~,AMAX] = max(LOGLIKS);
        data = RESULTS(AMAX).data;
        param = RESULTS(AMAX).param;
        reg = RESULTS(AMAX).reg;
        setting = RESULTS(AMAX).setting;

        % [param,reg] = getIdentification(param,reg,MODE);
        saveResults(outputFile,data,param,reg,setting,k,rr);
        disp(['   The score of factor ',num2str(k),' is ',num2str(param.LOGLIK),'. BW is ',num2str(setting.BW)]);
    end
end
disp(['## Results are saved in the folder Outputs/',outputFile,'/.']);
disp('-----------------------------------------------------------------');


end
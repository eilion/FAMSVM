function [outputFile] = saveResults(inputFile,data,param,reg,setting,MODE,VAR)

KK = setting.KK;
NU = setting.nu;

if KK < 10
    PATH = ['Outputs/',inputFile,'/',MODE,'/',VAR,'/nu0_',num2str(NU),'/nFactors_00',num2str(KK)];
elseif KK < 100
    PATH = ['Outputs/',inputFile,'/',MODE,'/',VAR,'/nu0_',num2str(NU),'/nFactors_0',num2str(KK)];
else
    PATH = ['Outputs/',inputFile,'/',MODE,'/',VAR,'/nu0_',num2str(NU),'/nFactors_',num2str(KK)];
end

if exist(PATH,'dir') == 7
    PATH0 = PATH;
    n = 0;
    DET = 1;
    while DET == 1
        n = n + 1;
        PATH = [PATH0,'(',num2str(n),')'];
        if exist(PATH,'dir') == 0
            DET = 0;
        end
    end
end

mkdir(PATH);

fileID = [PATH,'/results.mat'];
save(fileID,'data','param','reg','setting');

outputFile = PATH(9:end);


end
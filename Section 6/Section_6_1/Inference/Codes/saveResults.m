function [outputFile] = saveResults(outputFile,data,param,reg,setting,KK)

if KK < 10
    PATH = ['Outputs/',outputFile,'/nFactors_00',num2str(KK)];
elseif KK < 100
    PATH = ['Outputs/',outputFile,'/nFactors_0',num2str(KK)];
else
    PATH = ['Outputs/',outputFile,'/nFactors_',num2str(KK)];
end

if exist(PATH,'dir') ~= 7
    mkdir(PATH);
end

fileID = [PATH,'/results.mat'];
save(fileID,'data','param','reg','setting');

outputFile = PATH(9:end);


end
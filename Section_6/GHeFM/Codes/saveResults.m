function [outputFile] = saveResults(outputFile,data,param,reg,setting,KK,rr)

if rr < 10
    RR = ['Trial_00',num2str(rr)];
elseif rr < 100
    RR = ['Trial_0',num2str(rr)];
else
    RR = ['Trial_',num2str(rr)];
end

if KK < 10
    PATH = ['Outputs/',outputFile,'/',RR,'/nFactors_00',num2str(KK)];
elseif KK < 100
    PATH = ['Outputs/',outputFile,'/',RR,'/nFactors_0',num2str(KK)];
else
    PATH = ['Outputs/',outputFile,'/',RR,'/nFactors_',num2str(KK)];
end

if exist(PATH,'dir') ~= 7
    mkdir(PATH);
end

fileID = [PATH,'/results.mat'];
save(fileID,'data','param','reg','setting');

outputFile = PATH(9:end);


end
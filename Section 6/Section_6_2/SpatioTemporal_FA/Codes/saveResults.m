function [outputFile] = saveResults(inputFile,MODE_SITE,MODE_VAR,VAR,data,param,reg,setting)

PATH = ['Outputs/',inputFile,'/',MODE_SITE,'/',MODE_VAR,'/',VAR];

if exist(PATH,'dir') == 7
    n = 0;
    DET = 1;
    while DET == 1
        n = n + 1;
        PATH = ['Outputs/',inputFile,'/',MODE_SITE,'/',MODE_VAR,'/',VAR,'(',num2str(n),')'];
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
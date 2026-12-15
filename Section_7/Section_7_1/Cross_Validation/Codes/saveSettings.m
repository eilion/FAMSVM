function [outputFile] = saveSettings(inputFile,ID,MODE,VAR)

path = ['Outputs/',inputFile,'/',MODE,'/',VAR];
if exist(path,'dir') == 7
    n = 0;
    DET = 1;
    while DET == 1
        n = n + 1;
        path = ['Outputs/',inputFile,'/',MODE,'/',VAR,'(',num2str(n),')'];
        if exist(path,'dir') == 0
            DET = 0;
        end
    end
end

mkdir(path);

fileID = [path,'/CV_index.txt'];
writematrix(ID,fileID,'Delimiter','\t');


outputFile = path(9:end);


end
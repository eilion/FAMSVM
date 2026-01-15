function [outputFile] = saveSettings(inputFile,ID,MODE,VAR,NU)

path = ['Outputs/',inputFile,'/',MODE,'/',VAR,'/nu0_',num2str(NU)];
if exist(path,'dir') == 7
    n = 0;
    DET = 1;
    while DET == 1
        n = n + 1;
        path = ['Outputs/',inputFile,'/',MODE,'/',VAR,'/nu0_',num2str(NU),'(',num2str(n),')'];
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
function [setting] = getSetting(inputFile,nFactors_SITE,nFactors_VAR)

setting = struct('kernel',cell(1,1));

path = 'Defaults/setting.txt';
fileID = fopen(path);
INFO = textscan(fileID,'%s %s');
fclose(fileID);

setting.kernel = INFO{2}{strcmp(INFO{1},'kernel:')==1};
setting.KP = nFactors_SITE;
setting.KQ = nFactors_VAR;


path = ['Inputs/',inputFile,'/setting.txt'];
if exist(path,'file') == 2
    fileID = fopen(path);
    INFO = textscan(fileID,'%s %s');
    fclose(fileID);
    
    if sum(strcmp(INFO{1},'kernel:')==1) == 1
        setting.kernel = INFO{2}{strcmp(INFO{1},'kernel:')==1};
    end    
end


end
function [setting] = getSetting(inputFile)

setting = struct('kernel',cell(1,1));

path = 'Defaults/setting.txt';
fileID = fopen(path);
INFO = textscan(fileID,'%s %s');
fclose(fileID);

setting.kernel = INFO{2}{strcmp(INFO{1},'kernel:')==1};
setting.KK = str2double(INFO{2}{strcmp(INFO{1},'max_nFactors:')==1});


path = ['Inputs/',inputFile,'/setting.txt'];
if exist(path,'file') == 2
    fileID = fopen(path);
    INFO = textscan(fileID,'%s %s');
    fclose(fileID);
    
    if sum(strcmp(INFO{1},'kernel:')==1) == 1
        setting.kernel = INFO{2}{strcmp(INFO{1},'kernel:')==1};
    end
    
    if sum(strcmp(INFO{1},'max_nFactors:')==1) == 1
        setting.KK = str2double(INFO{2}{strcmp(INFO{1},'max_nFactors:')==1});
    end
end


end
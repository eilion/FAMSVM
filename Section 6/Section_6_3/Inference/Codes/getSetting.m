function [setting] = getSetting(inputFile,nFactors)

setting = struct('kernel',cell(1,1));

path = 'Defaults/setting.txt';
fileID = fopen(path);
INFO = textscan(fileID,'%s %s');
fclose(fileID);

setting.kernel = INFO{2}{strcmp(INFO{1},'kernel:')==1};
setting.KK = nFactors;
setting.nu = str2double(INFO{2}{strcmp(INFO{1},'nu_0:')==1});


path = ['Inputs/',inputFile,'/setting.txt'];
if exist(path,'file') == 2
    fileID = fopen(path);
    INFO = textscan(fileID,'%s %s');
    fclose(fileID);
    
    if sum(strcmp(INFO{1},'kernel:')==1) == 1
        setting.kernel = INFO{2}{strcmp(INFO{1},'kernel:')==1};
    end
    
    if sum(strcmp(INFO{1},'nu_0:')==1) == 1
        setting.nu = str2double(INFO{2}{strcmp(INFO{1},'nu_0:')==1});
    end
end


end
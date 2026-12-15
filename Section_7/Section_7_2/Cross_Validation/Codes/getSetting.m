function [setting,ID] = getSetting(inputFile)

setting = struct('kernel',cell(1,1));

path = 'Defaults/setting.txt';
fileID = fopen(path);
INFO = textscan(fileID,'%s %s');
fclose(fileID);

setting.kernel = INFO{2}{strcmp(INFO{1},'kernel:')==1};
setting.KK = str2double(INFO{2}{strcmp(INFO{1},'max_nFactors:')==1});
setting.nu = str2double(INFO{2}{strcmp(INFO{1},'nu_0:')==1});

CV_rate = str2double(INFO{2}{strcmp(INFO{1},'CV_rate:')==1});
nTrials = str2double(INFO{2}{strcmp(INFO{1},'nTrials:')==1});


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
    
    if sum(strcmp(INFO{1},'nu_0:')==1) == 1
        setting.nu = str2double(INFO{2}{strcmp(INFO{1},'nu_0:')==1});
    end

    if sum(strcmp(INFO{1},'CV_rate:')==1) == 1
        CV_rate = str2double(INFO{2}{strcmp(INFO{1},'CV_rate:')==1});
    end

    if sum(strcmp(INFO{1},'nTrials:')==1) == 1
        nTrials = str2double(INFO{2}{strcmp(INFO{1},'nTrials:')==1});
    end
end


path = ['Inputs/',inputFile,'/output.txt'];
Y = load(path);
N = size(Y,1);

path = ['Inputs/',inputFile,'/CV_index.txt'];
VV = ceil(N.*CV_rate./100);
if exist(path,'file') == 2
    ID = load(path);
    if size(ID,1) >= VV
        ID = ID(1:VV,:);
    else
        ID = zeros(VV,nTrials);
        for m = 1:nTrials
            ID(:,m) = randperm(N,ceil(N.*CV_rate./100));
        end
    end
else
    ID = zeros(VV,nTrials);
    for m = 1:nTrials
        ID(:,m) = randperm(N,ceil(N.*CV_rate./100));
    end
end


end
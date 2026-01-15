function [data,param,reg,HH,setting] = getData(inputFile,setting,VAR,ID)


path = ['Inputs/',inputFile,'/bandwidth_candidates.txt'];
if exist(path,'file') == 2
    HH = load(path);
else
    HH = load('Defaults/bandwidth_candidates.txt');
end


data = struct('X',cell(1,1));

path = ['Inputs/',inputFile,'/input.txt'];
data.X = load(path);

path = ['Inputs/',inputFile,'/output.txt'];
data.Y = load(path);

[~,Q] = size(data.Y);

data.X_rmv = data.X(ID);
data.Y_rmv = data.Y(ID,:);
data.X(ID,:) = [];
data.Y(ID,:) = [];


N = size(data.X,1);


if isnan(setting.KK)
    setting.KK = ceil(Q/5);
end


reg = struct('D',cell(1,1));
% reg.D = data.X;
reg.D = linspace(data.X(1),data.X(end),100)';

if strcmp(VAR,'homoscedastic')
    reg.D = reg.D(1,:);
end


N0 = size(reg.D,1);




data.XI = 0.1*ones(N,1);



param = struct('K',cell(1,1),'BETA',cell(1,1));
param.K = 1;
param.BETA = normrnd(0,0.01,[Q,param.K]);
param.SIGMA = ones(Q,1);


reg.LAMBDA = zeros(param.K,param.K,N0);
for d = 1:N0
    reg.LAMBDA(:,:,d) = eye(param.K);
end


setting.Y_stdv = ones(1,Q);


end
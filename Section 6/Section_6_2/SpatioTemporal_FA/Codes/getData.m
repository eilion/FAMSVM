function [data,param,reg,HH,setting] = getData(inputFile,setting,VAR)

path = ['Inputs/',inputFile,'/bandwidth_candidates.txt'];
if exist(path,'file') == 2
    HH = load(path);
else
    HH = load('Defaults/bandwidth_candidates.txt');
end


AA = load(['Inputs/',inputFile,'/data.mat']);

[Q,P,N] = size(AA.RAW);

data = struct('X',cell(1,1));

data.X = (1:N)';
data.Y = AA.RAW;


reg = struct('D',cell(1,1));
reg.D = data.X;

if strcmp(VAR,'homoscedastic')
    reg.D = reg.D(1,:);
end


N0 = size(reg.D,1);


param = struct('K',cell(1,1),'BETA_Q',cell(1,1),'BETA_P',cell(1,1));
param.KQ = setting.KQ;
param.KP = setting.KP;
param.BETA_Q = normrnd(0,0.01,[Q,param.KQ]);
param.BETA_P = normrnd(0,0.01,[P,param.KP]);
param.SIGMA = ones(Q,1);
param.PHI = ones(P,1);


reg.LAMBDA_Q = zeros(param.KQ,param.KQ,N0);
reg.LAMBDA_P = zeros(param.KP,param.KP,N0);
for d = 1:N0
    reg.LAMBDA_Q(:,:,d) = eye(param.KQ);
    reg.LAMBDA_P(:,:,d) = eye(param.KP);
end

setting.Y_mean = ones(Q,1);
setting.Y_stdv = ones(Q,1);

for q = 1:Q
    setting.Y_mean(q) = mean(reshape(data.Y(q,:,:),[P*N,1]));
    setting.Y_stdv(q) = sqrt(var(reshape(data.Y(q,:,:),[P*N,1])));
end


end
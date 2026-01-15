function [SCORE,LOGLIK,KK] = detNumFactors(outputFile)

PATH = ['Outputs/',outputFile,'/'];
list = dir(PATH);
list = list([list.isdir]);
list = list(~ismember({list(:).name},{'.','..'}));

P = length(list);
KK = cell(P,1);

for p = 1:P

    PATH = ['Outputs/',outputFile,'/',list(p).name,'/'];
    LIST = dir(PATH);
    LIST = LIST([LIST.isdir]);
    LIST = LIST(~ismember({LIST(:).name},{'.','..'}));

    L = length(LIST);

    LOGLIK = zeros(L,1);
    KK{p} = zeros(L,1);

    for ll = 1:L
        PATH = ['Outputs/',outputFile,'/',list(p).name,'/',LIST(ll).name,'/results.mat'];
        AA = load(PATH);
        param = AA.param;

        KK{p}(ll) = param.K;
        LOGLIK(ll) = param.LOGLIK;
    end

    [~,order] = sort(KK{p},'ascend');
    KK{p} = KK{p}(order);
    LOGLIK = LOGLIK(order);


    SCORE = LOGLIK;

    [~,amax] = max(SCORE);

    fig = figure;

    hold on;
    title('LOGLIK','FontSize',14);
    plot(KK{p},LOGLIK,'*--k');
    plot(KK{p}(amax),LOGLIK(amax),'*r','LineWidth',2);
    xlim([KK{p}(1)-0.5 KK{p}(end)+0.5]);
    xlabel('number of factors','FontSize',12);


    set(fig,'Position',[20 20 500 450]);
    movegui(fig,'center');
    drawnow;

    path = ['Outputs/',outputFile,'/',list(p).name,'/summary.fig'];
    savefig(fig,path);
end



end
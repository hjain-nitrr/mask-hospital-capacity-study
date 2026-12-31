function phase_sides(data)
% Two nearby starting states on opposite sides of the smaller periodic orbit.
f=mask_mc;k=.0039;r=1.07;
p=readmatrix(fullfile(fileparts(fileparts(mfilename('fullpath'))),'continuation','results','shooting.csv'),'NumHeaderLines',1);
i=fzero(@(i) balance(i,k,r),[12 50]);[~,e]=balance(i,k,r);
cfg=odeset('RelTol',2e-10,'AbsTol',2e-12,'MaxStep',.5,'NonNegative',1:4);
rows=[];
for j=1:2
    scale=[.94 1.06]; v=e+scale(j)*(p(1,1:4)'-e);
    [t,x]=ode45(@(t,x)f{2}(t,x,r,k),0:.25:12000,v,cfg);
    assert(all(x(:)>0)&&max(x(:,4))<100 && max(sum(x,2))<1500)
    late=x(t>=11000,3);
    if j==1,assert(max(abs(late-e(3)))<.02);else,assert(abs(max(late)-p(2,3))<.1);end
    rows(j,:)=[scale(j),v',min(late),max(late)];
    % Show enough turns to distinguish the two outcomes.
    if j==1,stop=6000;else,stop=6700;end
    keep=t<=stop;
    savefile=fullfile(data,sprintf('sides%d.mat',j));
    S=x(keep,1); I=x(keep,3); T=t(keep);
    save(savefile,'T','S','I','v','e','-v7')
end
disp(rows)
writetable(array2table(rows,'VariableNames',{'scale','S','E','I','H','minI_last1000','maxI_last1000'}),fullfile(data,'sides.csv'))
end
function [val,x]=balance(i,k,r)
h=100*k*i/(.012535+k*i);d=k*(100-h);e=(.281+d)*i/.8;
s=1500-e-26*i-1.0025*h;val=1500*(.281+d)/(s*(.281+100*k))-r;x=[s;e;i;h];
end

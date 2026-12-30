function phase_plot(data,target)
% Fig 7E-F. Use the model from the continuation and the exact R0 sections.
a=load(fullfile(data,'section075.mat')); k=a.k; fun=mask_mc;
B=[0 .447 .741];O=[.85 .325 .098];P=[.494 .184 .556];K=[.13 .13 .13];
cfg=odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',.5,'NonNegative',1:4);
out=[]; t=0:.25:3000; ph=cell(2,2);
for j=1:2
 rr=[.75 1.12];r=rr(j);s0=[660 840];clr=[B;P];
 e=fzero(@(i)balance(i,k,r),[12 50]);[~,x]=balance(e,k,r);
 ab=max(real(eig(fun{3}(0,x,r,k))));assert(ab<0)
 fg=figure('Visible','off','Color','w','Units','inches','Position',[1 1 3.72 2.65],...
 'PaperUnits','inches','PaperSize',[3.72 2.65],'PaperPosition',[0 0 3.72 2.65],...
 'Renderer','painters');
 ax=axes('Units','normalized','Position',[.185 .205 .765 .73],'FontName','Arial',...
 'FontSize',9,'LineWidth',.8,'Box','on','TickDir','in','XColor',K,'YColor',K);
 hold(ax,'on');grid(ax,'off');xlabel('Susceptible population, S','FontSize',10);ylabel('Infectious population, I','FontSize',10);
 hh=gobjects(1,3);
 for l=1:2
    v=[s0(l);12;35;94];[~,y]=ode45(@(t,x)fun{2}(t,x,r,k),t,v,cfg);
    assert(min(y(:))>=0 && max(y(:,4))<=100 && max(sum(y,2))<=1500.0001)
    if j==1 && l==2
       q=find(t==600);h0=1.281*(1-r)/k;bound=.012535*h0/(k*(100-h0));W=y(q,3)+.8/.81*y(q,2);
       assert(y(q,4)<h0 && W<bound);
       writetable(array2table([t(q) y(q,:) W h0 bound],'VariableNames',{'day','S','E','I','H','W','h0','bound'}),fullfile(data,'certificate.csv'))
    end
    ph{j,l}=y;out(end+1,:)=[r s0(l) x' ab y(end,:)];
    if j==1 && l==2,assert(y(end,3)<1e-6);else,assert(norm(y(end,:)'-x,inf)<.08);end
    hh(l)=plot(y(:,1),y(:,3),'Color',clr(l,:),'LineWidth',1);
    plot(y(1,1),y(1,3),'o','MarkerSize',3.6,'MarkerFaceColor','w','Color',clr(l,:))
 end
 if j==1
   hh(3)=plot(a.z(1,:),a.z(3,:),'Color',O,'LineWidth',1.55);
   xlim([200 1550]);ylim([-6 166]);
   plot(1500,0,'s','Color',K,'MarkerFaceColor',K,'MarkerSize',4)
   legend(hh,{'S(0) = 660','S(0) = 840','Unstable cycle'},'Box','off','Location','northeast','FontSize',8,'AutoUpdate','off')
 else
   xlim([100 900]);ylim([0 256]);legend(hh(1:2),{'S(0) = 660','S(0) = 840'},'Box','off','Location','northeast','FontSize',8,'AutoUpdate','off')
 end
 plot(x(1),x(3),'o','MarkerFaceColor',K,'MarkerSize',4,'Color',K)
 drawnow
 name=['Fig7' char('D'+j)];
 for d={'FIG','EPS','TIFF'}
    folder=fullfile(target,'panels',d{1});if ~isfolder(folder),mkdir(folder);end
 end
 savefig(fg,fullfile(target,'panels','FIG',[name '.fig']),'compact')
 print(fg,fullfile(target,'panels','EPS',[name '.eps']),'-depsc','-painters','-r300')
 print(fg,fullfile(target,'panels','TIFF',[name '.tif']),'-dtiff','-r300','-painters')
 close(fg)
end
writetable(array2table(out,'VariableNames',{'R0','S0','Sstar','Estar','Istar','Hstar','spectral_abscissa','S3000','E3000','I3000','H3000'}),fullfile(data,'phase_summary.csv'))
for j=1:2
 for l=1:2
  y=ph{j,l};sample=1:8:length(t);S=y(sample,1);I=y(sample,3);
  writematrix([t(sample)' S I],fullfile(data,sprintf('phase%d%d.csv',j,l)));
 end
end
end
function [val,x]=balance(i,k,r)
h=100*k*i/(.012535+k*i);d=k*(100-h);e=(.281+d)*i/.8;
s=1500-e-26*i-1.0025*h;val=1500*(.281+d)/(s*(.281+100*k))-r;x=[s;e;i;h];
end

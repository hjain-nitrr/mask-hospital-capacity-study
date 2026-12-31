function phase_plot(data,target)
% Fig 7E-F. Use the model from the continuation and the exact R0 sections.
a=load(fullfile(data,'section075.mat')); k=a.k; fun=mask_mc;
B=[0 0 1];O=[1 0 0];P=[0 0 0];K=P;
cfg=odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',.5,'NonNegative',1:4);
out=[]; t=0:.25:3000; ph=cell(2,2);
for j=1:2
 rr=[.75 1.12];r=rr(j);s0=[660 840];clr=[O;B];if j==2,clr=[B;B];end
 e=fzero(@(i)balance(i,k,r),[12 50]);[~,x]=balance(e,k,r);
 ab=max(real(eig(fun{3}(0,x,r,k))));assert(ab<0)
 fg=figure('Visible','off','Color','w','Units','inches','Position',[1 1 3.72 2.65],...
 'PaperUnits','inches','PaperSize',[3.72 2.65],'PaperPosition',[0 0 3.72 2.65],...
 'Renderer','painters');
 ax=axes('Units','normalized','Position',[.15 .194 .80 .755],'FontName','Times New Roman',...
 'FontSize',10,'LineWidth',.56,'Box','off','TickDir','in','XColor',K,'YColor',K);
 hold(ax,'on');grid(ax,'off');xlabel('S','FontSize',11,'FontAngle','italic');ylabel('I','FontSize',11,'FontAngle','italic');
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
    hh(l)=plot(y(:,1),y(:,3),'Color',clr(l,:),'LineWidth',.58);
    plot(y(1,1),y(1,3),'o','MarkerSize',3.6,'MarkerFaceColor','w','Color',clr(l,:))
 end
 if j==1
   hh(3)=plot(a.z(1,:),a.z(3,:),'Color',K,'LineWidth',.97);
   xlim([200 1550]);ylim([-3 152]);
   plot(1500,0,'s','Color',K,'MarkerFaceColor',K,'MarkerSize',3)
   [~,m]=max(a.z(3,:));
   pointer(935,127,a.z(1,m),a.z(3,m),'Unstable limit cycle');
   pointer(1010,87,x(1),x(3),{'Stable endemic','equilibrium point'});
 else
   xlim([50 910]);ylim([0 256]);
   pointer(606,162,x(1),x(3),{'Stable endemic','equilibrium point'});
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
function pointer(tx,ty,px,py,lab)
 ax=gca;pos=ax.Position;xx=xlim;yy=ylim;
 text(tx,ty,lab,'FontName','Times New Roman','FontAngle','italic','FontWeight','bold','FontSize',8.4);
 annotation('arrow',pos(1)+([tx-10 px]-xx(1))/diff(xx)*pos(3),...
 pos(2)+([ty-2 py]-yy(1))/diff(yy)*pos(4),'HeadWidth',4,'HeadLength',5,'LineWidth',.45)
end
function [val,x]=balance(i,k,r)
h=100*k*i/(.012535+k*i);d=k*(100-h);e=(.281+d)*i/.8;
s=1500-e-26*i-1.0025*h;val=1500*(.281+d)/(s*(.281+100*k))-r;x=[s;e;i;h];
end

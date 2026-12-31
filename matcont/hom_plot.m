function hom_plot(data,target)
% Generate separate period and phase panels from the extended MatCont runs.
B=[0 0 1];O=[1 0 0];P=[0 0 0];K=P;
for d={'PNG','EPS','TIFF','FIG'}
 folder=fullfile(target,'panels',d{1});if ~isfolder(folder),mkdir(folder);end
end

for j=[3,5]
 m=load(fullfile(data,sprintf('hom%d_3.mat',j)));
 c=readmatrix(fullfile(data,sprintf('cycles%d.csv',j)),'NumHeaderLines',1);
 if j==3, a='C';d='E';else,a='D';d='F';end
 start('R_0','Period (model days)');
 col=B;if j==5,col=O;end
 plot(c(:,2),c(:,3),'Color',col);
 if j==3,xlim([.976 1.03]);ylim([0 5600]);xticks([.98 .99 1 1.01 1.02 1.03]);
 else,xlim([.62 .98]);ylim([0 2050]);xticks(.65:.05:.95);end
 finish(['Fig5' a])
 start('S','I');
 plot(m.orbit(1,:),m.orbit(3,:),'Color',col);
 plot(m.saddle(1),m.saddle(3),'s','MarkerSize',5,'MarkerFaceColor',K,'Color',K);
 if j==3,xlim([970 1510]);ylim([-1 27]);else,xlim([0 1600]);ylim([-24 450]);end
 finish(['Fig5' d])
end
function start(xlab,ylab)
 figure('Visible','off','Color','w','Units','inches','Position',[1 1 3.72 2.65],...
 'PaperUnits','inches','PaperSize',[3.72 2.65],'PaperPosition',[0 0 3.72 2.65],...
 'DefaultLineLineWidth',1.35,'Renderer','painters');
 ax=axes('Units','normalized','Position',[.15 .194 .80 .755],'FontName','Times New Roman',...
 'FontSize',9,'LineWidth',.8,'Box','off','TickDir','in','XColor',K,'YColor',K,'ZColor',K);
 hold(ax,'on');grid(ax,'off');xlabel(xlab,'FontSize',11,'FontAngle','italic');ylabel(ylab,'FontSize',11,'FontAngle','italic');
end
function finish(name)
 drawnow;ff=gcf;
 savefig(ff,fullfile(target,'panels','FIG',[name '.fig']),'compact');
 print(ff,fullfile(target,'panels','EPS',[name '.eps']),'-depsc','-painters','-r300');
 print(ff,fullfile(target,'panels','TIFF',[name '.tif']),'-dtiff','-r300','-painters');
 close(ff)
end
end

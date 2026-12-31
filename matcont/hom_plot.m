function hom_plot(data,target)
% Generate separate period and phase panels from the extended MatCont runs.
B=[0 .447 .741];O=[.85 .325 .098];P=[.494 .184 .556];K=[.13 .13 .13];
for d={'PNG','EPS','TIFF','FIG'}
 folder=fullfile(target,'panels',d{1});if ~isfolder(folder),mkdir(folder);end
end

for j=[3,5]
 m=load(fullfile(data,sprintf('hom%d_3.mat',j)));
 c=readmatrix(fullfile(data,sprintf('cycles%d.csv',j)),'NumHeaderLines',1);
 if j==3, a='C';d='E';else,a='D';d='F';end
 start('R_0','Period (model days)');
 plot(c(:,2),c(:,3),'Color',B);
 if j==3,xlim([.976 1.03]);ylim([0 5600]);xticks([.98 .99 1 1.01 1.02 1.03]);
 else,xlim([.62 .98]);ylim([0 2050]);xticks(.65:.05:.95);end
 finish(['Fig5' a])
 start('Susceptible population, S','Infectious population, I');
 plot(m.orbit(1,:),m.orbit(3,:),'Color',B);
 plot(m.saddle(1),m.saddle(3),'s','MarkerSize',5,'MarkerFaceColor',O,'Color',O);
 if j==3,xlim([970 1510]);ylim([-1 27]);else,xlim([0 1600]);ylim([-24 450]);end
 finish(['Fig5' d])
end
function start(xlab,ylab)
 figure('Visible','off','Color','w','Units','inches','Position',[1 1 3.72 2.65],...
 'PaperUnits','inches','PaperSize',[3.72 2.65],'PaperPosition',[0 0 3.72 2.65],...
 'DefaultLineLineWidth',1.35,'Renderer','painters');
 ax=axes('Units','normalized','Position',[.185 .205 .765 .73],'FontName','Arial',...
 'FontSize',9,'LineWidth',.8,'Box','on','TickDir','in','XColor',K,'YColor',K,'ZColor',K);
 hold(ax,'on');grid(ax,'off');xlabel(xlab,'FontSize',10);ylabel(ylab,'FontSize',10);
end
function finish(name)
 drawnow;ff=gcf;
 savefig(ff,fullfile(target,'panels','FIG',[name '.fig']),'compact');
 print(ff,fullfile(target,'panels','EPS',[name '.eps']),'-depsc','-painters','-r300');
 print(ff,fullfile(target,'panels','TIFF',[name '.tif']),'-dtiff','-r300','-painters');
 close(ff)
end
end

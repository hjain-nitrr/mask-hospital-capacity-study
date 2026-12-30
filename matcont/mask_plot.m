function mask_plot(data,target)
% Replot MatCont branches with native MATLAB graphics. Output is relative to target.
load(fullfile(data,'plot_data.mat'),'eq','lc','hopf');
B=[0 .447 .741];O=[.85 .325 .098];P=[.494 .184 .556];K=[.13 .13 .13];
for d={'PNG','EPS','TIFF','FIG'}
 folder=fullfile(target,'panels',d{1});if ~isfolder(folder),mkdir(folder);end
end
X={[.88 1.24],[.972 1.04],[.958 1.005],[.936 1.06],[.64 1.16],[.30 1.08]};
Y={[-1 14],[-.75 10],[-1 14],[-2 34],[-3 38],[-3 46]};
names={'Fig4A','Fig4B','Fig5A','Fig5B','Fig6A','Fig7A'};
jj=[1 2 5 6 7 8];
for z=1:6
 a=eq{jj(z)}; start('R_0','Infectious population, I');
 xlim(X{z});ylim(Y{z});r=a.df(5,:);i=a.df(3,:);
 h1=line([r(r<1) 1],[i(r<1) 0],'Color',B,'LineWidth',1.45);
 h2=line([1 r(r>1)],[0 i(r>1)],'Color',O,'LineWidth',1.45);
 cuts=unique([1 a.lp a.hi size(a.X,2)]);
 for k=2:length(cuts)
    ix=cuts(k-1):cuts(k);c=B;if a.spec(ix(ceil(end/2)))>0,c=O;end
    plot(a.X(5,ix),a.X(3,ix),'Color',c,'LineWidth',1.5);
 end
 if z==3
    u=lc{1};v=lc{2};p=find(u.R<=.978 & (1:numel(u.R))>1); q=fliplr(find(v.R>.978 & (1:numel(v.R))>1));
    rr=[hopf(1,2) u.R(p) v.R(q) hopf(2,2)];
    assert(all(diff(rr)>0));
    plot(rr,[hopf(1,3) u.peak(p) v.peak(q) hopf(2,3)],'Color',P);
    plot(rr,[hopf(1,3) u.low(p) v.low(q) hopf(2,3)],'Color',P);
 elseif z==4
    u=lc{3};p=2:length(u.R);
    plot([hopf(3,2) u.R(p)],[hopf(3,3) u.peak(p)],'Color',P);
    plot([hopf(3,2) u.R(p)],[hopf(3,3) u.low(p)],'Color',P);
 end
 if ~isempty(a.lp)
    dy=.09;if z==3,dy=-.09;end
    mark(a.X(5,a.lp),a.X(3,a.lp),'SN',-.032,dy,'s');
 end
 if z~=3 && z~=4
    dx=.06;if z==1 || z==6,dx=-.065;end
    mark(1,0,'TC',dx,.062,'d');
 end
 for k=1:length(a.hi)
    l='H';dx=-.045;dy=.06;
    if numel(a.hi)>1,l=['H_' num2str(k)];end
    if k==2,dx=.055;dy=-.06;end
    mark(a.X(5,a.hi(k)),a.X(3,a.hi(k)),l,dx,dy,'o');
 end
 if z<3,legend([h1 h2],{'Stable','Unstable'},'Location','northwest','Box','off','FontSize',8);end
 finish(names{z});
end
for n=6:7
 a=eq{n+1};u=lc{n-2};
 name=sprintf('Fig%d',n);
 start('R_0','S'); set(gca,'Position',[.155 .20 .75 .75]);zlabel('I');view(-52,26);set(gca,'BoxStyle','full');
 ids=round(linspace(12,length(u.R),11));
 for ix=ids
   c=O;if u.rho(ix)<1,c=P;end
   y=u.loops{u.ids==ix};plot3(repmat(u.R(ix),1,size(y,2)),y(1,:),y(2,:),'Color',c,'LineWidth',1.05);
 end
 if n==6,xlim([1 1.08]);xticks(1:.02:1.08);else,xlim([.63 .85]);end
 finish([name 'B']);
 for h=1:2
    ix=u.rt(h);y=u.loops{u.ids==ix};c=O;if u.rho(ix)<1,c=P;end
    start('Susceptible population, S','Infectious population, I');
    plot(y(1,:),y(2,:),'Color',c);
    m=a.lp:size(a.X,2);xy=interp1(a.X(5,m),a.X([1 3],m)',u.R(ix),'pchip');
    plot(xy(1),xy(2),'o','MarkerSize',4,'MarkerFaceColor',B,'Color',B);
    if n==6,xlim([300 1450]);ylim([-8 190]);elseif h==1,xlim([400 740]);ylim([0 80]);else,xlim([240 960]);ylim([0 172]);end
    finish([name char('B'+h)]);
 end
end
start('Endemic infectious population, I','10^3 max Re(\zeta)');
cols=[B;O;P];hh=gobjects(1,3);
for j=1:3
 a=eq{j+2};ix=a.X(3,:)>=4.12 & a.X(3,:)<11.1;
 hh(j)=plot(a.X(3,ix),1000*a.spec(ix),'Color',cols(j,:));
end
xlim([4 11.3]);ylim([-1.6 .24]);yline(0,'Color',K,'LineWidth',.65);
legend(hh,{'0.00150','0.00157','0.00165'},'Location','southwest','Box','off','FontSize',8);
finish('Fig8A')
u=lc{4};lp=u.lp;rt=u.rt;
start('R_0','Infectious population, I');xlim([1 1.08]);ylim([-7 205]);
for q={'peak','low'}
 y=u.(q{1});plot(u.R(2:lp),y(2:lp),'Color',O);plot(u.R(lp:end),y(lp:end),'Color',P);
end
plot(u.R(2:end),u.peak(2:end)-u.A(2:end),'Color',B);
plot(u.R(rt),u.peak(rt),'o','MarkerSize',4,'Color',K,'MarkerFaceColor','w');
mark(hopf(4,2),hopf(4,3),'H',-.032,.055,'o');mark(u.R(lp),u.peak(lp),'LPC',-.093,.01,'s');
finish('Fig8B')
for l=1:2
 if l==1,yy=u.R;lab='R_0';else,yy=u.rho;lab='Largest nontrivial modulus';end
 start('Peak displacement, A',lab);p=find(u.A>=98);
 xlim([96 166]);if l==2,yline(1,'Color',K,'LineWidth',.65);ylim([.38 1.23]);else,ylim([1.059 1.077]);end
 plot(u.A(p),yy(p),'Color',K,'LineWidth',.75);
 for side=1:2
   if side==1,c=O;ii=p(p<lp);else,c=P;ii=p(p>lp);end
   plot(u.A(ii),yy(ii),'o','Color',c,'MarkerFaceColor',c,'MarkerSize',3.4);
 end
 plot(u.A(lp),yy(lp),'s','Color',K,'MarkerFaceColor','w','MarkerSize',4);
 finish(['Fig8' char('B'+l)]);
end
function start(xlab,ylab)
 figure('Visible','off','Color','w','Units','inches','Position',[1 1 3.72 2.65],...
 'PaperUnits','inches','PaperSize',[3.72 2.65],'PaperPosition',[0 0 3.72 2.65],...
 'DefaultLineLineWidth',1.35,'Renderer','painters');
 ax=axes('Units','normalized','Position',[.185 .205 .765 .73],'FontName','Arial',...
 'FontSize',9,'LineWidth',.8,'Box','on','TickDir','in','XColor',K,'YColor',K,'ZColor',K);
 hold(ax,'on');grid(ax,'off');xlabel(xlab,'FontSize',10);ylabel(ylab,'FontSize',10);
end
function mark(rx,iy,str,dx,dy,shape)
 plot(rx,iy,shape,'MarkerSize',4,'MarkerFaceColor','w','Color',K,'LineWidth',.95);
 text(rx+dx*diff(xlim),iy+dy*diff(ylim),str,'FontName','Arial','FontSize',8.5,'HorizontalAlignment','center');
end
function finish(name)
 drawnow;ff=gcf;
 savefig(ff,fullfile(target,'panels','FIG',[name '.fig']),'compact');
 print(ff,fullfile(target,'panels','EPS',[name '.eps']),'-depsc','-painters','-r300');
 print(ff,fullfile(target,'panels','TIFF',[name '.tif']),'-dtiff','-r300','-painters');
 close(ff)
end
end

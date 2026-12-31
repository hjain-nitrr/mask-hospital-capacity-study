function mask_plot(data,target,onlyOriginal)
if nargin<3,onlyOriginal=false;end
% Replot MatCont branches with native MATLAB graphics. Output is relative to target.
load(fullfile(data,'plot_data.mat'),'eq','lc','hopf');
B=[0 0 1];O=[1 0 0];P=B;K=[0 0 0];
for d={'PNG','EPS','TIFF','FIG'}
 folder=fullfile(target,'panels',d{1});if ~isfolder(folder),mkdir(folder);end
end
X={[.954 1.09],[.96 1.04],[.95 1.022],[.923 1.068],[.5 1.4],[.22 1.04]};
Y={[-.025 8.8],[-.045 15],[-.052 15],[-.12 33],[-.16 45],[-.18 48]};
names={'Fig4A','Fig4B','Fig5A','Fig5B','Fig6A','Fig7A'};
jj=[1 2 5 6 7 8];
for z=1:6
 a=eq{jj(z)};start('R_0','I');set(gca,'Box','off','Layer','bottom')
 xlim(X{z});ylim(Y{z});set(gca,'FontSize',10,'LineWidth',.56,'Position',[.13 .185 .775 .745]); 
 set([get(gca,'XLabel') get(gca,'YLabel')],'FontSize',11,'FontWeight','bold')
 if z==1,xticks(.96:.02:1.08);yticks(0:2:8);elseif z==2,xticks(.96:.02:1.04);yticks(0:5:15);end
 if z==3 || z==4
    if z==3
       u=lc{1};v=lc{2};p=find(u.R<=.978 & (1:numel(u.R))>1); q=fliplr(find(v.R>.978 & (1:numel(v.R))>1));
       rr=[hopf(1,2) u.R(p) v.R(q) hopf(2,2)];
       ma=[hopf(1,3) u.peak(p) v.peak(q) hopf(2,3)];
       mi=[hopf(1,3) u.low(p) v.low(q) hopf(2,3)];
       assert(all(diff(rr)>0))
    else
       u=lc{3};p=2:length(u.R);rr=[hopf(3,2) u.R(p)];ma=[hopf(3,3) u.peak(p)];mi=[hopf(3,3) u.low(p)];
       ext=load(fullfile(data,'range3.mat'));rr=[rr ext.R];mi=[mi ext.low];ma=[ma ext.peak];assert(all(diff(rr)<0));
    end
    % Vertical sections represent the range of I attained on one periodic orbit.
    % Interpolate the envelope only for drawing the dense vertical strokes.
    % The data files retain the original MatCont node spacing.
    q=linspace(rr(1),rr(end),145);
    line([q;q],[interp1(rr,mi,q,'pchip');interp1(rr,ma,q,'pchip')],'Color',B,'LineWidth',.24);
    plot(rr,ma,'Color',B,'LineWidth',.63);plot(rr,mi,'Color',B,'LineWidth',.63)
 end
 line([X{z}(1) 1],[0 0],'Color',B,'LineWidth',.74);
 line([1 X{z}(2)],[0 0],'Color',O,'LineWidth',.74);
 cuts=unique([1 a.lp a.hi size(a.X,2)]);
 for k=2:length(cuts)
    ix=cuts(k-1):cuts(k);c=B;if a.spec(ix(ceil(end/2)))>0,c=O;end
    rx=a.X(5,ix);iy=a.X(3,ix);
    if k==2,rx=[1 rx];iy=[0 iy];end
    plot(rx,iy,'Color',c,'LineWidth',.76);
 end
 if ~isempty(a.lp)
    dx=-.047;dy=0;
    if z==5 || z==6,dx=.053;end
    if z==3,dy=-.026;end
    if z==4,dx=-.051;dy=-.012;end
    mark(a.X(5,a.lp),a.X(3,a.lp),'SN',dx,dy,'o');
 end
 plot(1,0,'k.','MarkerSize',6);
 for k=1:length(a.hi)
    l='H';dx=.035;dy=.055;
    if numel(a.hi)>1,l=['H_' num2str(k)];dx=-.037;dy=.06;end
    if k==2,dx=.04;dy=-.06;end
    if z>=5,dx=-.02;dy=.062;end
    mark(a.X(5,a.hi(k)),a.X(3,a.hi(k)),l,dx,dy,'o');
 end
 if z>=5
    base=gca;u=lc{z-1};r=a.X(5,a.hi);iy=a.X(3,a.hi);
    if z==5,xx=[.589 .343 .297 .202];else,xx=[.57 .316 .32 .249];end
    if z==6
       ext=load(fullfile(data,'range5.mat'));
       u.R=[u.R ext.R];u.peak=[u.peak ext.peak];u.low=[u.low ext.low];
    end
    pos=base.Position;
    annotation('arrow',[xx(1)+.115 pos(1)+(r-X{z}(1))/diff(X{z})*pos(3)+.005],...
      [xx(2)+xx(4)+.012 pos(2)+(iy-Y{z}(1))/diff(Y{z})*pos(4)-.016],...
      'LineWidth',.6,'HeadWidth',4,'HeadLength',5);
    axes('Position',xx,'FontName','Times New Roman','FontSize',7.5,'Box','off','LineWidth',.55,'XColor',K,'YColor',K);hold on
    if z==5, ii={2:u.lp,u.lp:length(u.R)};xlim([1.005 1.077]);ylim([0 200]);xticks([1.02 1.05 1.07]);
    else,ii={2:length(u.R)};xlim([.64 .96]);ylim([0 435]);xticks([.7 .8 .9]);end
    xlabel('R_0','FontSize',8,'FontAngle','italic');ylabel('I','FontSize',8,'FontAngle','italic');
    for b=1:numel(ii)
       id=ii{b}; c=O;if b==2,c=B;end
       line([u.R(id);u.R(id)],[u.low(id);u.peak(id)],'Color',c,'LineWidth',.26)
       plot(u.R(id),u.peak(id),'Color',c,'LineWidth',.65);
       plot(u.R(id),u.low(id),'Color',c,'LineWidth',.65);
    end
 end
 finish(names{z});
end
for n=6:7
 a=eq{n+1};u=lc{n-2};
 name=sprintf('Fig%d',n);
 if n==6,start('R_0','S');view(34,17);else,start('S','R_0');view(32,18);end
 set(gca,'Position',[.135 .19 .765 .78]);zlabel('I','FontSize',12,'FontAngle','italic');set(gca,'BoxStyle','back','XTickLabelRotation',0,'YTickLabelRotation',0,'FontSize',8.5);
 L=load(fullfile(data,sprintf('portrait%d.mat',n-2)));
 assert(max(abs(L.R-u.R(2:end)))<1e-12);
 if n==7,ext=load(fullfile(data,'range5.mat'));L.R=[L.R ext.R];L.S=[L.S ext.S];L.I=[L.I ext.I];end
 for ix=1:length(L.R)
   c=O;if n==6 && u.rho(ix+1)<1,c=B;end
   r=repmat(L.R(ix),size(L.S,1),1);
   if n==6,plot3(r,L.S(:,ix),L.I(:,ix),'Color',c,'LineWidth',.42);
   else,plot3(L.S(:,ix),r,L.I(:,ix),'Color',c,'LineWidth',.39);end
 end
 if n==6,xlim([1 1.08]);xticks(1:.02:1.08);ylim([300 1450]);yticks([500 1000 1400]);zlim([0 200]);
 else,xlim([100 1500]);xticks([500 1000 1500]);ylim([.63 .96]);yticks(.7:.1:.9);zlim([0 430]);end
 finish([name 'B']);
 for h=1:2
    if n==7 && onlyOriginal,continue,end
    if n==6
       start('S','I');set(gca,'Box','off','LineWidth',.58,'Position',[.132 .18 .785 .753],'FontSize',10)
       xlim([270 1460]);ylim([0 205]);
       if h==1
          inside=load(fullfile(data,'sides1.mat'));plot(inside.S,inside.I,'Color',B,'LineWidth',.52)
          ix=u.rt(1);y=u.loops{u.ids==ix};plot(y(1,:),y(2,:),'k','LineWidth',1.08);
          plot(inside.e(1),inside.e(3),'k.','MarkerSize',5)
          pointer(907,154,585,128,'Unstable limit cycle');
          pointer(951,82,inside.e(1),inside.e(3),{'Stable endemic','equilibrium point'});
       else
          inside=load(fullfile(data,'sides1.mat'));outside=load(fullfile(data,'sides2.mat'));
          plot(inside.S,inside.I,'Color',O,'LineWidth',.55)
          plot(outside.S,outside.I,'Color',B,'LineWidth',.55)
          ix=u.rt(2);y=u.loops{u.ids==ix};plot(y(1,:),y(2,:),'k','LineWidth',1.08)
          plot(inside.e(1),inside.e(3),'k.','MarkerSize',5)
          pointer(850,188,626,173,'Stable limit cycle');
          pointer(1020,132,inside.e(1),inside.e(3),{'Stable endemic','equilibrium point'});
       end
       finish([name char('B'+h)]);continue
    end
    ix=u.rt(h);y=u.loops{u.ids==ix};c=O;if u.rho(ix)<1,c=B;end
    start('S','I');set(gca,'Box','off')
    plot(y(1,:),y(2,:),'Color',c,'LineWidth',.74);
    m=a.lp:size(a.X,2);xy=interp1(a.X(5,m),a.X([1 3],m)',u.R(ix),'pchip');
    plot(xy(1),xy(2),'o','MarkerSize',3.4,'MarkerFaceColor',B,'Color',B);
    if n==6,xlim([300 1450]);ylim([0 190]);elseif h==1,xlim([400 740]);ylim([0 80]);else,xlim([220 980]);ylim([0 172]);end
    lab='Unstable limit cycle';if u.rho(ix)<1,lab='Stable limit cycle';end
    [pk,id]=max(y(2,:));px=y(1,id);xt=max(px+.13*diff(xlim),min(xlim)+.56*diff(xlim));yt=pk*.88;if n==7 && h==1,yt=pk*1.015;xt=590;end
    ax=gca;pos=ax.Position;xx=(px-min(xlim))/diff(xlim);yy=pk/max(ylim);
    annotation('arrow',[pos(1)+(xt-min(xlim))/diff(xlim)*pos(3)-.012 pos(1)+xx*pos(3)],...
      [pos(2)+yt/max(ylim)*pos(4) pos(2)+yy*pos(4)],'HeadWidth',4,'HeadLength',5,'LineWidth',.55)
    text(xt,yt,lab,'FontSize',8.5,'FontName','Times New Roman','FontAngle','italic')
    finish([name char('B'+h)]);
 end
end
if onlyOriginal,return,end
start('Endemic infectious population, I','10^3 max Re(\zeta)');
cols=[B;O;K];hh=gobjects(1,3);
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
function pointer(tx,ty,px,py,lab)
 ax=gca;pos=ax.Position;xx=xlim;yy=ylim;
 text(tx,ty,lab,'FontName','Times New Roman','FontAngle','italic','FontWeight','bold','FontSize',8.3);
 annotation('arrow',pos(1)+([tx-10 px]-xx(1))/diff(xx)*pos(3),...
 pos(2)+([ty-2 py]-yy(1))/diff(yy)*pos(4),'HeadWidth',4,'HeadLength',5,'LineWidth',.45)
end
function start(xlab,ylab)
 figure('Visible','off','Color','w','Units','inches','Position',[1 1 3.72 2.65],...
 'PaperUnits','inches','PaperSize',[3.72 2.65],'PaperPosition',[0 0 3.72 2.65],...
 'DefaultLineLineWidth',1.1,'Renderer','painters');
 ax=axes('Units','normalized','Position',[.15 .194 .80 .755],'FontName','Times New Roman',...
 'FontSize',9,'LineWidth',.8,'Box','on','TickDir','in','XColor',K,'YColor',K,'ZColor',K);
 hold(ax,'on');grid(ax,'off');xlabel(xlab,'FontSize',11,'FontAngle','italic');ylabel(ylab,'FontSize',11,'FontAngle','italic');
end
function mark(rx,iy,str,dx,dy,shape)
 plot(rx,iy,shape,'MarkerSize',2.9,'MarkerFaceColor',K,'Color',K,'LineWidth',.65);
 text(rx+dx*diff(xlim),iy+dy*diff(ylim),str,'FontName','Times New Roman','FontSize',10,'FontAngle','italic','FontWeight','bold','HorizontalAlignment','center');
end
function finish(name)
 drawnow;ff=gcf;
 savefig(ff,fullfile(target,'panels','FIG',[name '.fig']),'compact');
 print(ff,fullfile(target,'panels','EPS',[name '.eps']),'-depsc','-painters','-r300');
 print(ff,fullfile(target,'panels','TIFF',[name '.tif']),'-dtiff','-r300','-painters');
 close(ff)
end
end

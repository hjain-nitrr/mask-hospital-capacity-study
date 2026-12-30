function mask_extract(raw,out)
% Convert native MatCont output to portable plotting data.
if ~isfolder(out), mkdir(out);end
f=mask_mc; hopf=[]; eq=cell(8,1);lc=cell(5,1);
for j=1:8
 a=load(fullfile(raw,sprintf('eq%d.mat',j)));b=load(fullfile(raw,sprintf('df%d.mat',j)));
 X=a.x; k=a.k;spec=zeros(1,size(X,2));
 for u=1:size(X,2)
    J=f{3}(0,X(1:4,u),X(5,u),k);spec(u)=max(real(eig(J)));
    assert(norm(f{2}(0,X(1:4,u),X(5,u),k),inf)<1e-7)
 end
 lp=[];hi=[];
 for u=2:length(a.s)-1
    s=a.s(u);i=s.index;
    if strcmp(s.msg,'Hopf')
       e=eig(f{3}(0,X(1:4,i),X(5,i),k));[omega,ix]=max(imag(e));
       assert(omega>1e-4 && abs(real(e(ix)))<1e-8 && sum(real(e)<-1e-7)==2)
       hi(end+1)=i;hopf(end+1,:)=[k X(5,i) X(3,i) omega s.data.lyapunov s.data.lyapunov/omega];
    elseif strcmp(strtrim(s.label),'LP')
       lp=i;
    end
 end
 eq{j}=struct('X',X,'k',k,'spec',spec,'df',b.x,'lp',lp,'hi',hi);
end
assert(size(hopf,1)==5)
writetable(array2table(hopf,'VariableNames',{'kappa','R0','I','omega','MatCont_coefficient','l1'}),fullfile(out,'hopf.csv'))
fold=[];checks=[];
for j=1:6
 if j==6,a=load(fullfile(raw,'fine','lc4.mat'));else,a=load(fullfile(raw,sprintf('lc%d.mat',j)));end
 x=a.x;R=x(end,:);T=x(end-1,:);n=length(R);
 rho=nan(1,n);peak=rho;low=rho;err=rho;Ieq=rho;
 rt=[a.s(strcmp({a.s.label},'RT')).index]; lp=[a.s(strcmp({a.s.label},'LPC')).index];
 if j>=4,assert(numel(rt)==2);end
 if j==4 || j==6
   assert(numel(lp)==1 && lp>rt(1) && lp<rt(2));
   s=a.s(strcmp({a.s.label},'LPC'));
   fold(end+1,:)=[a.nt R(lp) T(lp) s.data.lpccoefficient];
 end
 for u=2:n
   y=reshape(x(1:end-2,u),4,[]);
   assert(min(y(:))>0 && max(y(4,:))<100 && max(sum(y))<1500 && norm(y(:,1)-y(:,end),inf)<1e-6)
   mu=a.f(end-3:end,u);[err(u),ix]=min(abs(mu-1));mu(ix)=[];rho(u)=max(abs(mu));
   % Interpolate within each MatCont collocation interval at 40 substeps.
   V=reshape(y(3,:),[],1);ix=(1:5)'+4*(0:a.nt-1);
   z=zeros(41,a.nt);t=(0:.1:4)';
   for q=0:4
      other=setdiff(0:4,q);z=z+prod((t-other)./(q-other),2)*V(ix(q+1,:))';
   end
   peak(u)=max(z(:));low(u)=min(z(:));
   if j==4 || j==6
      Ieq(u)=interp1(eq{7}.X(5,eq{7}.lp:end),eq{7}.X(3,eq{7}.lp:end),R(u),'pchip');
   end
 end
 if j==4 || j==6
   assert(rho(lp-1)>1 && rho(lp+1)<1)
   assert(max(abs(R(rt)-1.07))<1e-7)
 end
 if j>=4
   for u=rt,checks(end+1,:)=[j a.nt R(u) T(u) peak(u) low(u) rho(u) err(u)];end
 end
 if j==6,continue,end
 if j<=3,assert(all(rho(5:end)<1));end
 if j==5,assert(all(rho(5:end)>1));end
 ids=[];loops={};
 if j>=4
    ids=unique([round(linspace(12,n,11)),rt,lp]);
    for v=1:length(ids)
       u=ids(v); y=reshape(x(1:end-2,u),4,[]);
       loops{v}=y([1 3],:);
    end
 end
 lc{j}=struct('R',R,'T',T,'peak',peak,'low',low,'rho',rho,'err',err,'A',peak-Ieq,'rt',rt,'lp',lp,'ids',ids,'loops',{loops});
end
assert(abs(diff(fold(:,2)))<1e-6)
writetable(array2table(fold,'VariableNames',{'intervals','R0','period','LPC_coefficient'}),fullfile(out,'fold.csv'))
writetable(array2table(checks,'VariableNames',{'branch','intervals','R0','period','Imax','Imin','rho','neutral_error'}),fullfile(out,'sections.csv'))
save(fullfile(out,'plot_data.mat'),'eq','lc','hopf','fold','checks')
disp(fold);disp(checks)
end

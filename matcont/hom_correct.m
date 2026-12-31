function hom_correct(mc,raw,out,j,ix,nmesh,tag)
% Start MatCont Hom from a long periodic solution, fixing kappa for correction.
base=pwd;addpath(fileparts(mfilename('fullpath')));cd(mc);init;cd(base)
clear global cds eds lds hds sOutput homds
global cds homds lds
D=load(fullfile(out,sprintf('long%d_60.mat',j)));
a=load(fullfile(raw,sprintf('eq%d.mat',j+3)));h=a.s(strcmp({a.s.msg},'Hopf')).index;
k=a.k;P=[a.x(5,h);k];X=a.x(1:4,h);
init_EP_EP(@mask_mc,X,P,1);init_H_LC(@mask_mc,X,P,1,.02,D.nt,4);
cycle=D.x(:,ix);R=cycle(end);T=cycle(end-1);mesh=D.f(:,ix)';
set_ntst_ncol(D.nt,4,mesh);
Z=reshape(cycle(1:end-2),4,[]);F=mask_mc;lds.upoldp=T*F{2}(0,Z(:,1),R,k)*ones(1,size(Z,2));
for i=1:size(Z,2),lds.upoldp(:,i)=T*F{2}(0,Z(:,i),R,k);end
fprintf('START j=%d ix=%d R=%.11f T=%.3f n=%d\n',j,ix,R,T,nmesh)
[x,~]=init_LC_Hom(@mask_mc,cycle,D.s(end),[R;k],[1 2],nmesh,4,[0 1 1],T/2,1,1);
hh=homoclinic;hh{11}(x,[]);nc=homds.ncoords;ip=nc+6;
% Keep the duration fixed. Let both endpoint distances vary.
assert(homds.npos==1)
homds.upold=reshape(x(1:nc),4,[]);
for u=1:size(homds.upold,2),homds.upoldp(:,u)=2*homds.T*F{2}(0,homds.upold(:,u),R,k);end
homds.upoldp=homds.upoldp/max(abs(homds.upoldp(:)));
cds.options.Increment=1e-6;
% The integral phase condition removes the time shift.
for i=1:16
  y=hh{1}(x);
  fprintf('Iter %d T %.8g res %.9g R %.12g\n',i,2*homds.T,norm(y,inf),x(ip-1))
  if norm(y,inf)<2e-7,break,end
  A=hh{4}(x);A(:,ip)=[];
  delta=-A\y;
  x=x+[delta(1:ip-1);0;delta(ip:end)];
end
assert(norm(y,inf)<2e-7);
saddle=x(nc+(1:4)); R=x(ip-1); duration=2*homds.T;t=homds.finemsh*duration;
orbit=reshape(x(1:nc),4,[]);eigvals=eig(F{3}(0,saddle,R,k));
res=norm(y,inf);
[V,L,W]=eig(F{3}(0,saddle,R,k)); [~,u]=max(real(diag(L)));
d0=orbit(:,1)-saddle;d1=orbit(:,end)-saddle;
proj=[norm(d0-V(:,u)*(V(:,u)'*d0)),abs(W(:,u)'*d1)];
fprintf('R %.12g endpoints %.6g %.6g projections %.3g %.3g\n',R,norm(d0),norm(d1),proj)
assert(all(proj<1e-6) && all(orbit(:)>0) && sum(real(eigvals)>0)==1)
save(fullfile(out,[tag '.mat']),'t','orbit','R','k','saddle','duration','res','eigvals','ix','nmesh','proj')
end

function section_run(mc,raw,data)
% Follow the kappa=0.01 family to the additional section R0=0.75.
base=pwd;addpath(fileparts(mfilename('fullpath')));cd(mc);init;cd(base);
clear global cds eds lds hds sOutput
a=load(fullfile(raw,'eq8.mat'));
h=a.s(strcmp({a.s.msg},'Hopf')).index; k=a.k; R=a.x(5,h);x=a.x(1:4,h);
init_EP_EP(@mask_section,x,[R;k],1);
[x0,v0]=init_H_LC(@mask_section,x,[R;k],1,.02,60,4);
opt=contset;opt.Multipliers=1;opt.Singularities=0;opt.Adapt=3;opt.MaxNumPoints=60;
opt.InitStepsize=1;opt.MaxStepsize=85;opt.MinStepsize=1e-6;
opt.MaxCorrIters=15;opt.MaxNewtonIters=10;opt.FunTolerance=1e-8;opt.VarTolerance=1e-7;
opt.TestTolerance=1e-8;opt.MaxTestIters=25;opt.Userfunctions=1;
opt.UserfunctionsInfo=struct('state',1,'name','R0=0.75','label','RT');
[x,~,s,~,f]=cont(@limitcycle,x0,v0,opt);
ix=[s(strcmp({s.label},'RT')).index];assert(isscalar(ix));
T=x(end-1,ix);R=x(end,ix);z=reshape(x(1:end-2,ix),4,[]);
mu=f(end-3:end,ix);[err,i]=min(abs(mu-1));mu(i)=[];rho=max(abs(mu));
assert(abs(R-.75)<1e-7 && err<1e-6 && rho>1);
save(fullfile(raw,'section075.mat'),'x','s','f','ix','k')
save(fullfile(data,'section075.mat'),'T','R','z','rho','err','k')
fprintf('T %.12f R %.12f rho %.12f neutral %.3g\n',T,R,rho,err);
end

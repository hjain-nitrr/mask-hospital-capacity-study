function long_cycles(mc,raw,out,j,nt,N,step)
% Extend the indicated MatCont branch, saving interval meshes and diagnostics.
base=pwd;addpath(fileparts(mfilename('fullpath')));cd(mc);init;cd(base)
clear global cds eds lds hds sOutput homds
if ~isfolder(out),mkdir(out);end
a=load(fullfile(raw,sprintf('eq%d.mat',j+3)));
hs=find(strcmp({a.s.msg},'Hopf'));assert(isscalar(hs))
h=a.s(hs).index;k=a.k;R=a.x(5,h);X=a.x(1:4,h);
fprintf('MATLAB %s j=%d nt=%d Hopf R=%.11f k=%g\n',version,j,nt,R,k)
init_EP_EP(@mask_mc,X,[R;k],1);
[x0,v0]=init_H_LC(@mask_mc,X,[R;k],1,.02,nt,4);
opt=contset; opt.Multipliers=0;opt.Singularities=0;opt.Adapt=3;
opt.MaxNumPoints=N;opt.InitStepsize=1;opt.MaxStepsize=step;opt.MinStepsize=1e-6;
opt.MaxCorrIters=15;opt.MaxNewtonIters=10;opt.FunTolerance=1e-8;opt.VarTolerance=1e-7;
[x,v,s,~,f]=cont(@limitcycle,x0,v0,opt);
tag=fullfile(out,sprintf('long%d_%d',j,nt));
save([tag '.mat'],'x','v','s','f','nt','k','step','N','j')
fprintf('Accepted points: %d; R=%.12g T=%.6f\n',size(x,2),x(end,end),x(end-1,end))
end

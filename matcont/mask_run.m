function mask_run(mc,out,mode)
base=pwd; src=fileparts(mfilename('fullpath')); addpath(src);
cd(mc);init;cd(base);
if ~isfolder(out),mkdir(out);end
fprintf('MATLAB %s, MatCont %s\n',version,which('cont'));
K=[.0007 .0014 .0015 .00157 .00165 .0018 .0039 .01];
if contains(mode,'d')
for j=1:8
 clear global cds eds lds hds sOutput
 k=K(j);[x0,~]=init_EP_EP(@mask_mc,[1500;0;0;0],[.25;k],1);
 opt=contset;opt.Singularities=0;opt.MaxNumPoints=150;
 opt.InitStepsize=.01;opt.MaxStepsize=.01;opt.FunTolerance=1e-10;
 [x,~,s]=cont(@equilibrium,x0,[0;0;0;0;1],opt);
 assert(size(x,2)==150 && x(5,end)>1.25 && all(diff(x(5,:))>0) && max(abs(x(3,:)))<1e-8);
 save(fullfile(out,sprintf('df%d.mat',j)),'x','k');
end
end
if startsWith(mode,'e')
for j=1:8
 clear global cds eds lds hds sOutput
 k=K(j); [state,R]=positive(.002,k);
 [x0,~]=init_EP_EP(@mask_mc,state,[R;k],1);
 [state2,R2]=positive(.002001,k);v=[state2;R2]-x0;v=v/norm(v);
 opt=contset; opt.Singularities=1; opt.Eigenvalues=1; opt.MaxNumPoints=475;
 opt.InitStepsize=.1;opt.MaxStepsize=2.8;opt.MinStepsize=1e-7;
 opt.FunTolerance=1e-10;opt.VarTolerance=1e-9;opt.TestTolerance=1e-9;
 [x,~,s]=cont(@equilibrium,x0,v,opt);
 fprintf('E %d N %d end %g I=%g\n',j,size(x,2),x(5,end),x(3,end));
 save(fullfile(out,sprintf('eq%d.mat',j)),'x','s','k');
end
end
for j=1:5
 if ~contains(mode,num2str(j)),continue,end
 clear global cds eds lds hds sOutput
 a=load(fullfile(out,sprintf('eq%d.mat',max(5,j+3))));
 hs=find(strcmp({a.s.msg},'Hopf'));ind=a.s(hs(1+(j==2))).index;
 k=a.k;state=a.x(1:4,ind);R=a.x(5,ind);
 fprintf('START H%d R=%.12f I=%.9f\n',j,R,state(3));
 init_EP_EP(@mask_mc,state,[R;k],1);
 nt=60;nc=4;
 if contains(mode,'fine'),nt=90;end
 [x0,v0]=init_H_LC(@mask_mc,state,[R;k],1,.02,nt,nc);
 opt=contset;opt.Multipliers=1;opt.Singularities=0;opt.Adapt=3;
 N=[72 72 79 117 68]; step=[38 38 52 90 85];opt.MaxNumPoints=N(j);opt.InitStepsize=1;opt.MaxStepsize=step(j);opt.MinStepsize=1e-6;
 opt.MaxCorrIters=15;opt.MaxNewtonIters=10;opt.FunTolerance=1e-8;opt.VarTolerance=1e-7;
 opt.TestTolerance=1e-8;opt.MaxTestIters=25;
 if j>=4
   opt.Userfunctions=1;opt.UserfunctionsInfo=struct('state',1,'name','Fixed R0','label','RT');
 end
 if j==4
   opt.Singularities=1;opt.IgnoreSingularity=[1 2 4];
 end
 if nt==90,opt.MaxNumPoints=142;end
 [x,~,s,~,f]=cont(@limitcycle,x0,v0,opt);
 assert(size(x,2)>60);
 fprintf('LC%d size %dx%d f %dx%d\n',j,size(x),size(f));
 save(fullfile(out,sprintf('lc%d.mat',j)),'x','s','f','k','nt','nc');
end
end
function [x,R]=positive(i,k)
h=100*k*i/(.012535+k*i);d=k*(100-h);e=(.281+d)*i/.8;
s=1500-e-26*i-1.0025*h;R=1500*(.281+d)/(s*(.281+100*k));x=[s;e;i;h];
end

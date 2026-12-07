function results = run_mask_pulse_study(outputDir, mode, makeFigures)
% A separate experiment for the EXISTING four-state model in main_1.tex.
% No old figure, program, or parameter file is edited.
% Example:
%   run_mask_pulse_study(fullfile(pwd,'new_pulse_results'),'pilot')
% Modes: smoke (4 runs), pilot (216 runs before exclusions), full (up to 6000).
% These are constructed dynamical scenarios, NOT an empirical COVID fit.

if nargin < 1, outputDir = fullfile(pwd,'new_pulse_results'); end
if nargin < 2, mode = 'pilot'; end
if nargin < 3, makeFigures = true; end
mode = char(mode);
if isfolder(outputDir)
    listing = dir(outputDir); listing = listing(~ismember({listing.name},{'.','..'}));
    assert(isempty(listing),'Choose a new output directory; existing results are preserved.');
else
    mkdir(outputDir);
end

% Source-table values; ranges are resolved explicitly for this NEW study.
P.Lambda=15; P.mu=0.01; P.sigma=0.8; P.r=0.021;
P.rh=0.00251; P.mui=0.25; P.xi=0.0001; P.kappa=0.0014;
P.em=0.5; P.p0=0.46; P.Href=100;
% beta is chosen below to construct a verified bistable example, not fitted.
cfg=struct('mode',mode,'evaluationHorizon',365,'followupLimit',16000, ...
    'RelTol',1e-8,'AbsTol',1e-10,'MaxStep',2,'sampleStep',0.5, ...
    'attractorTol',5e-5,'residualTol',1e-7,'stateTolerance',1e-6, ...
    'makeFigures',logical(makeFigures));

switch mode
    case 'smoke'
        cfg.coverages=[P.p0,1]; cfg.durations=[0,240];
        cfg.seedFactors=1; cfg.bedFactors=1;
    case 'pilot'
        cfg.coverages=[P.p0,0.65,0.85,1];
        cfg.durations=[0,10,30,60,120,240];
        cfg.seedFactors=[0.9,1,1.1]; cfg.bedFactors=[0.99,1,1.01];
    case 'full'
        cfg.coverages=unique([P.p0,linspace(0.5,1,11)]);
        cfg.durations=unique([0,5,10,linspace(20,240,17)]);
        cfg.seedFactors=[0.8,0.9,1,1.1,1.2];
        cfg.bedFactors=[0.98,0.99,1,1.01,1.02];
    otherwise
        error('Mode must be smoke, pilot, or full.');
end
assert(max(cfg.durations)<=cfg.evaluationHorizon);

% Select beta only from this explicit finite target list. Both equilibria
% are verified from the actual Jacobian, not the erroneous printed quartic.
targets=[0.99,0.995,0.999,0.985,0.98,0.975,0.97,0.96,0.95,0.925,0.9];
chosen=false;
for target=targets
    P.beta=target*P.mu*(P.sigma+P.mu)*(P.kappa*P.Href+P.r+P.mui+P.mu) ...
        /(P.Lambda*P.sigma*(1-P.em*P.p0));
    [low,high,ok,why]=equilibria(P,P.Href);
    if ok, chosen=true; break; end
end
assert(chosen,'No bistable example found. Check assumptions; do not force a label.');
P.targetR0=target;
fprintf('Constructed baseline beta=%.12g, R0=%.9g.\n',P.beta,target);

% Cross-check characteristic coefficients using principal polynomial and
% the determinant identity I Qprime at the selected positive equilibria.
verify_equilibrium(P,P.Href,low); verify_equilibrium(P,P.Href,high);

rows=struct([]); excluded=struct([]); n=0; ne=0;
for bf=cfg.bedFactors
    Hb=P.Href*bf;
    [low,high,ok,why]=equilibria(P,Hb);
    if ~ok
        ne=ne+1; excluded(ne).beds=Hb; excluded(ne).reason=string(why); %#ok<AGROW>
        fprintf('Excluded beds=%g: %s\n',Hb,why); continue;
    end
    for sf=cfg.seedFactors
        y0=high;
        % Vary epidemic state but preserve the endemic total population.
        y0(2:4)=sf*high(2:4); y0(1)=sum(high)-sum(y0(2:4));
        assert(all(y0>=0) && y0(4)<=Hb,'Infeasible initial perturbation.');
        for pc=cfg.coverages
            for duration=cfg.durations
                n=n+1;
                row=one_run(P,cfg,Hb,y0,pc,duration,high);
                row.run=n; row.seed_factor=sf;
                row.initial_S=y0(1); row.initial_E=y0(2);
                row.initial_I=y0(3); row.initial_H=y0(4);
                row.lower_equilibrium_I=low(3); row.upper_equilibrium_I=high(3);
                if n==1, rows=row; else, rows(n)=row; end %#ok<AGROW>
                if mod(n,24)==0, fprintf('Completed %d simulations.\n',n); end
            end
        end
    end
end
assert(n>0,'All cases excluded.');
results=struct2table(rows);
results=movevars(results,'run','Before',1);
writetable(results,fullfile(outputDir,'pulse_runs.csv'));
if ne>0, writetable(struct2table(excluded),fullfile(outputDir,'excluded_scenarios.csv')); end

summary=aggregate_results(results);
writetable(summary,fullfile(outputDir,'pulse_summary.csv'));
minimum=smallest_tested_duration(summary);
writetable(minimum,fullfile(outputDir,'smallest_successful_tested_duration.csv'));

% Necessary sanity checks, unrelated to whether the new hypothesis succeeds.
sameBaseline=(abs(results.pulse_coverage-P.p0)<1e-12 | results.pulse_duration==0);
assert(all(results.outcome(sameBaseline)=="persistent"), ...
    'A no-campaign case did not return to the verified endemic equilibrium. Inspect it.');
assert(all(results.min_state>=-cfg.stateTolerance));
assert(all(results.max_capacity_excess<=cfg.stateTolerance));
assert(all(results.baseline_R0<1));

metadata=struct('matlab_version',version,'source','Original four-state equation labelled model', ...
    'parameter_origin','Constructed illustrative scenario using stated table values and explicit choices', ...
    'claim_limit','A finite grid in an illustrative bistable regime; no empirical fit or global threshold estimate', ...
    'outcome_definition','Convergence within state and residual tolerances after restoring baseline coverage', ...
    'metrics_window','365 days for every row; long followup is used only for attractor classification', ...
    'minimum_definition','Smallest successful TESTED duration, not a proven or continuous optimum');
save(fullfile(outputDir,'study_inputs_and_results.mat'),'P','cfg','results','summary','metadata');
fid=fopen(fullfile(outputDir,'configuration.json'),'w');
assert(fid>=0); clean=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',jsonencode(struct('parameters',P,'configuration',cfg,'metadata',metadata),'PrettyPrint',true));
if cfg.makeFigures
    try
        make_figures(results,summary,outputDir);
    catch graphicsError
        warning('Simulation tables are complete; figure export failed: %s',graphicsError.message);
        graphicsLog=fopen(fullfile(outputDir,'graphics_export_error.txt'),'w');
        if graphicsLog>=0,fprintf(graphicsLog,'%s',graphicsError.message);fclose(graphicsLog);end
    end
end
fprintf('Finished %d runs; unresolved=%d. Outputs: %s\n',height(results), ...
    sum(results.outcome=="unresolved"),outputDir);
end

function row=one_run(P,cfg,Hb,y0,pc,duration,high)
% Augmented states: S,E,I,H, cumulative S->E infections, H person-days, deaths.
z=[y0;0;0;0]; tt=[]; yy=[]; minState=min(y0); capExcess=y0(4)-Hb;
if duration>0
    [t,y,z,mi,ce]=segment(P,cfg,Hb,pc,z,0,duration,true);
    tt=t; yy=y; minState=min(minState,mi); capExcess=max(capExcess,ce);
end
if duration<cfg.evaluationHorizon
    [t,y,z,mi,ce]=segment(P,cfg,Hb,P.p0,z,duration,cfg.evaluationHorizon,true);
    tt=[tt;t]; yy=[yy;y]; %#ok<AGROW>
    minState=min(minState,mi); capExcess=max(capExcess,ce);
end
metrics=z(5:7); sampledPeakI=max(yy(:,3)); sampledPeakH=max(yy(:,4));
tend=cfg.evaluationHorizon; dfe=[P.Lambda/P.mu;0;0;0];
[outcome,errorDFE,errorEndemic,residual]=classify(P,cfg,Hb,z(1:4),dfe,high);
while outcome=="unresolved" && tend<cfg.followupLimit
    stop=min(cfg.followupLimit,max(tend+1000,2*tend));
    [~,~,z,mi,ce]=segment(P,cfg,Hb,P.p0,z,tend,stop,false);
    tend=stop; minState=min(minState,mi); capExcess=max(capExcess,ce);
    [outcome,errorDFE,errorEndemic,residual]=classify(P,cfg,Hb,z(1:4),dfe,high);
end
row=struct('beds',Hb,'pulse_coverage',pc,'pulse_duration',duration, ...
    'baseline_R0',R0(P,Hb,P.p0),'campaign_R0',R0(P,Hb,pc), ...
    'campaign_no_hospital_number',R0(P,0,pc), ...
    'additional_coverage_days',(pc-P.p0)*duration, ...
    'cumulative_infections_365',metrics(1),'hospital_person_days_365',metrics(2), ...
    'disease_deaths_365',metrics(3),'sampled_peak_I_365',sampledPeakI, ...
    'sampled_peak_H_365',sampledPeakH,'outcome',outcome, ...
    'classification_time',tend,'error_to_DFE',errorDFE, ...
    'error_to_endemic',errorEndemic,'final_residual',residual, ...
    'min_state',minState,'max_capacity_excess',capExcess);
end

function [t,y,z,mi,ce]=segment(P,cfg,Hb,p,z,t0,t1,dense)
opts=odeset('RelTol',cfg.RelTol,'AbsTol',cfg.AbsTol,'MaxStep',cfg.MaxStep, ...
    'NonNegative',1:7);
sol=ode15s(@(~,x)augmented_rhs(P,Hb,p,x),[t0,t1],z,opts);
assert(abs(sol.x(end)-t1)<=1e-9*max(1,t1),'ODE solver stopped early.');
if dense
    t=unique([t0:cfg.sampleStep:t1,t1]).';
    y=deval(sol,t).';
else
    t=sol.x.'; y=sol.y.';
end
assert(all(isfinite(y),'all'),'Nonfinite state encountered.');
mi=min(y(:,1:4),[],'all'); ce=max(y(:,4)-Hb);
assert(mi>=-cfg.stateTolerance && ce<=cfg.stateTolerance,'State or capacity invariant violated.');
z=sol.y(:,end);
end

function f=augmented_rhs(P,Hb,p,z)
x=z(1:4); f=[rhs(P,Hb,p,x); ...
    P.beta*(1-P.em*p)*x(1)*x(3);x(4);P.mui*x(3)+P.xi*P.mui*x(4)];
end

function f=rhs(P,Hb,p,x)
S=x(1); E=x(2); I=x(3); H=x(4);
inc=P.beta*(1-P.em*p)*S*I; adm=P.kappa*(Hb-H)*I;
f=[P.Lambda-inc+P.rh*H+P.r*I-P.mu*S; ...
    inc-(P.sigma+P.mu)*E; ...
    P.sigma*E-adm-(P.r+P.mui+P.mu)*I; ...
    adm-(P.rh+P.xi*P.mui+P.mu)*H];
end

function J=jacobian(P,Hb,p,x)
q=P.beta*(1-P.em*p); S=x(1);I=x(3);H=x(4);
J=[-q*I-P.mu,0,P.r-q*S,P.rh; ...
    q*I,-P.sigma-P.mu,q*S,0; ...
    0,P.sigma,-P.kappa*(Hb-H)-P.r-P.mui-P.mu,P.kappa*I; ...
    0,0,P.kappa*(Hb-H),-P.kappa*I-P.rh-P.xi*P.mui-P.mu];
end

function [A2,A1,A0]=quadratic(P,Hb)
q=P.beta*(1-P.em*P.p0); a=P.sigma+P.mu;b=P.r+P.mui+P.mu;
c=P.rh+P.xi*P.mui+P.mu;K=P.kappa*Hb;
A2=P.kappa*q*(a*b-P.sigma*P.r);
A1=a*(P.mu*b*P.kappa+q*c*(b+K))-P.sigma*q*(P.Lambda*P.kappa+P.r*c+P.rh*K);
A0=c*(P.mu*a*(b+K)-P.sigma*q*P.Lambda);
end

function [low,high,ok,why]=equilibria(P,Hb)
low=[];high=[];ok=false;why='';
if R0(P,Hb,P.p0)>=1,why='DFE is not locally asymptotically stable';return;end
[A2,A1,A0]=quadratic(P,Hb);D=A1^2-4*A2*A0;
if A2<=0 || A1>=0 || A0<=0 || D<=0,why='Not two distinct positive endemic roots';return;end
rootsI=sort([(-A1-sqrt(D))/(2*A2),(-A1+sqrt(D))/(2*A2)]);
q=P.beta*(1-P.em*P.p0);a=P.sigma+P.mu;b=P.r+P.mui+P.mu;c=P.rh+P.xi*P.mui+P.mu;
points=zeros(4,2);
for j=1:2
    I=rootsI(j);H=P.kappa*Hb*I/(P.kappa*I+c);
    E=I*(b+P.kappa*(Hb-H))/P.sigma;S=a*E/(q*I);
    points(:,j)=[S;E;I;H];
end
low=points(:,1);high=points(:,2);
if any(points<0,'all') || any(points(4,:)>Hb),why='Infeasible endemic coordinates';return;end
if max(real(eig(jacobian(P,Hb,P.p0,high))))>=-1e-8
    why='Upper endemic equilibrium is not verified stable';return;
end
if max(real(eig(jacobian(P,Hb,P.p0,low))))<=1e-8
    why='Lower endemic equilibrium is not verified unstable';return;
end
ok=true;
end

function verify_equilibrium(P,Hb,x)
assert(norm(rhs(P,Hb,P.p0,x),inf)<1e-8,'Nonzero equilibrium residual.');
assert(sum(x)<=P.Lambda/P.mu+1e-8 && x(4)<=Hb);
J=jacobian(P,Hb,P.p0,x);coef=poly(J);[A2,A1,~]=quadratic(P,Hb);
expected=x(3)*(2*A2*x(3)+A1);
assert(abs(det(J)-expected)<1e-10*max(1,abs(expected)));
assert(abs(coef(end)-det(J))<1e-10);
% Orthogonal derivative check against the ODE, not the printed coefficients.
Jn=zeros(4);h=1e-4;
for j=1:4
    v=zeros(4,1);v(j)=h;
    Jn(:,j)=(rhs(P,Hb,P.p0,x+v)-rhs(P,Hb,P.p0,x-v))/(2*h);
end
assert(norm(J-Jn,inf)<1e-7,'Jacobian finite-difference check failed.');
end

function r=R0(P,Hb,p)
r=P.Lambda*P.sigma*P.beta*(1-P.em*p) ...
    /(P.mu*(P.sigma+P.mu)*(P.kappa*Hb+P.r+P.mui+P.mu));
end

function [label,ed,ee,res]=classify(P,cfg,Hb,y,dfe,high)
ed=max(abs(y-dfe)./(1+abs(dfe)));
ee=max(abs(y-high)./(1+abs(high)));
res=max(abs(rhs(P,Hb,P.p0,y))./(1+abs(y)));
label="unresolved";
if ed<=cfg.attractorTol && res<=cfg.residualTol,label="elimination";
elseif ee<=cfg.attractorTol && res<=cfg.residualTol,label="persistent";end
end

function out=aggregate_results(T)
[keys,~,groups]=unique([T.beds,T.pulse_coverage,T.pulse_duration],'rows');
out=array2table(keys,'VariableNames',{'beds','pulse_coverage','pulse_duration'});
out.n_seeds=accumarray(groups,1);
out.n_elimination=accumarray(groups,double(T.outcome=="elimination"));
out.n_persistent=accumarray(groups,double(T.outcome=="persistent"));
out.n_unresolved=accumarray(groups,double(T.outcome=="unresolved"));
out.fraction_elimination=out.n_elimination./out.n_seeds;
out.all_tested_seeds_eliminate=out.n_elimination==out.n_seeds;
end

function out=smallest_tested_duration(T)
keys=unique([T.beds,T.pulse_coverage],'rows');v=nan(size(keys,1),1);
for j=1:size(keys,1)
    mask=T.beds==keys(j,1) & T.pulse_coverage==keys(j,2) & T.all_tested_seeds_eliminate;
    if any(mask),v(j)=min(T.pulse_duration(mask));end
end
out=array2table([keys,v],'VariableNames',{'beds','pulse_coverage','smallest_successful_tested_duration'});
end

function make_figures(T,S,outdir)
beds=unique(S.beds);fig=figure('Visible','off','Color','w');
tiledlayout(1,numel(beds),'Padding','compact');
for j=1:numel(beds)
    nexttile;w=S(S.beds==beds(j),:);p=unique(w.pulse_coverage);d=unique(w.pulse_duration);
    M=nan(numel(d),numel(p));U=M;
    for k=1:height(w)
        ii=find(d==w.pulse_duration(k));jj=find(p==w.pulse_coverage(k));
        M(ii,jj)=w.fraction_elimination(k);U(ii,jj)=w.n_unresolved(k);
    end
    imagesc(1:numel(p),1:numel(d),M);axis xy;caxis([0,1]);colorbar;hold on;
    xticks(1:numel(p));xticklabels(compose('%.2f',p));
    yticks(1:numel(d));yticklabels(compose('%g',d));
    [ii,jj]=find(U>0);plot(jj,ii,'kx','MarkerSize',9);
    xlabel('Temporary mask coverage');ylabel('Campaign duration');box on;grid off;
end
exportgraphics(fig,fullfile(outdir,'pulse_success_map.png'),'Resolution',180);
close(fig);

fig=figure('Visible','off','Color','w');hold on;
for j=1:numel(beds)
    m=T.beds==beds(j) & abs(T.seed_factor-1)<1e-12;
    scatter(T.additional_coverage_days(m),T.cumulative_infections_365(m), ...
        35,double(T.outcome(m)=="elimination"),'filled','DisplayName',sprintf('%g beds',beds(j)));
end
xlabel('Additional mask coverage x campaign duration (fraction-days)');
ylabel('Cumulative new infections over the common 365-day window');
box on;grid off;
colorbar;exportgraphics(fig,fullfile(outdir,'campaign_effort_and_burden.png'),'Resolution',180);close(fig);
end

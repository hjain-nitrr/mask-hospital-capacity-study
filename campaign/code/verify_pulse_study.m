function checks=verify_pulse_study(inputMatFile,outputDir)
% Independent integrator/step refinement of selected new pilot cases.
% Reads the saved new study; does not rerun or edit old manuscript programs.
if ~isfolder(outputDir),mkdir(outputDir);end
D=load(inputMatFile,'P','cfg','results');P=D.P;cfg=D.cfg;T=D.results;
selected=[];beds=unique(T.beds);
for bed=beds.'
    m=T.beds==bed & abs(T.seed_factor-1)<1e-12;
    W=T(m,:);idx=find(m);
    levels=sort(unique(W.pulse_coverage));
    for pc=levels.'
        success=W.pulse_coverage==pc & W.outcome=="elimination";
        if ~any(success),continue;end
        first=min(W.pulse_duration(success));
        a=find(W.pulse_coverage==pc & W.pulse_duration==first,1);
        selected(end+1)=idx(a); %#ok<AGROW>
        previous=W.pulse_duration(W.pulse_coverage==pc & W.pulse_duration<first);
        if ~isempty(previous)
            a=find(W.pulse_coverage==pc & W.pulse_duration==max(previous),1);
            selected(end+1)=idx(a); %#ok<AGROW>
        end
        break; % lowest tested coverage that succeeds, once per bed
    end
end
selected=unique([selected,find(T.pulse_duration==0 & abs(T.seed_factor-1)<1e-12,1)]);
checks=table();
opts=odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',1,'NonNegative',1:7);
for j=1:numel(selected)
    r=T(selected(j),:);z=[r.initial_S;r.initial_E;r.initial_I;r.initial_H;0;0;0];
    Hb=r.beds;pc=r.pulse_coverage;dur=r.pulse_duration;
    if dur>0,z=advance(z,0,dur,pc);end
    if dur<365,z=advance(z,dur,365,P.p0);end
    measured=z(5:7);old=[r.cumulative_infections_365;r.hospital_person_days_365;r.disease_deaths_365];
    rel=max(abs(measured-old)./max(1,abs(old)));
    if r.classification_time>365,z=advance(z,365,r.classification_time,P.p0);end
    a=P.sigma+P.mu;b=P.r+P.mui+P.mu;c=P.rh+P.xi*P.mui+P.mu;
    q=P.beta*(1-P.em*P.p0);ii=r.upper_equilibrium_I;
    hh=P.kappa*Hb*ii/(P.kappa*ii+c);ee=ii*(b+P.kappa*(Hb-hh))/P.sigma;
    high=[a*ee/(q*ii);ee;ii;hh];dfe=[P.Lambda/P.mu;0;0;0];
    ed=max(abs(z(1:4)-dfe)./(1+abs(dfe)));eh=max(abs(z(1:4)-high)./(1+abs(high)));
    f=alternative_rhs(z,P.p0);res=max(abs(f(1:4))./(1+abs(z(1:4))));
    outcome="unresolved";
    if ed<=cfg.attractorTol && res<=cfg.residualTol,outcome="elimination";
    elseif eh<=cfg.attractorTol && res<=cfg.residualTol,outcome="persistent";end
    row=table(r.run,r.outcome,outcome,rel,ed,eh,res, ...
        'VariableNames',{'run','pilot_outcome','refined_outcome','max_relative_metric_difference','error_DFE','error_endemic','residual'});
    checks=[checks;row]; %#ok<AGROW>
end
writetable(checks,fullfile(outputDir,'ode45_refinement_checks.csv'));
assert(all(checks.pilot_outcome==checks.refined_outcome),'An outcome is sensitive to integration settings.');
assert(all(checks.max_relative_metric_difference<1e-5),'Common-horizon metrics require further refinement.');
disp(checks);

    function z1=advance(z0,t0,t1,p)
        sol=ode45(@(~,x)alternative_rhs(x,p),[t0,t1],z0,opts);
        assert(abs(sol.x(end)-t1)<1e-7*max(1,t1));
        assert(min(sol.y(1:4,:),[],'all')>=-cfg.stateTolerance);
        assert(max(sol.y(4,:)-Hb)<=cfg.stateTolerance);
        z1=sol.y(:,end);
    end
    function f=alternative_rhs(z,p)
        % Written separately to check the ode15s implementation.
        infection=P.beta*(1-P.em*p)*z(1)*z(3);
        hospitalization=P.kappa*Hb*z(3)-P.kappa*z(4)*z(3);
        f=[P.Lambda-P.mu*z(1)-infection+P.r*z(3)+P.rh*z(4); ...
           infection-(P.mu+P.sigma)*z(2); ...
           P.sigma*z(2)-(P.mu+P.r+P.mui)*z(3)-hospitalization; ...
           hospitalization-(P.mu+P.rh+P.xi*P.mui)*z(4); ...
           infection;z(4);P.mui*z(3)+P.xi*P.mui*z(4)];
    end
end

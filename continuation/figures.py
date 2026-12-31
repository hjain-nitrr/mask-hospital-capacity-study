"""From repository root run python continuation/figures.py OUTPUT_DIR."""
from compute import *
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt,dates as mdates
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator,FixedLocator,NullFormatter
import pandas as pd
from PIL import Image,ImageFont,ImageDraw
from matplotlib import font_manager
from scipy.optimize import brentq
root=Path.cwd();target=Path(sys.argv[1]);src=root/'continuation/results'
png=target/'panels/PNG';eps=target/'panels/EPS';tif=target/'panels/TIFF'
for folder in [png,eps,tif,target/'figure_uploads',target/'figure_previews']:folder.mkdir(exist_ok=True,parents=True)
blue,red,gold,violet,green,cyan,wine,grey='#0072BD','#D95319','#EDB120','#7E2F8E','#77AC30','#4DBEEE','#A2142F','#33383f'
mb,mo,mg,mp=blue,red,gold,violet
blue,red,grey,violet='#0000ff','#ff0000','#000000','#000000'
plt.rcParams.update({'font.family':'Times New Roman','axes.labelweight':'bold','axes.labelsize':10,'xtick.top':True,'ytick.right':True,'font.size':9,'mathtext.fontset':'stix','axes.grid':False,'legend.fontsize':8,'axes.linewidth':.8,'xtick.direction':'in','ytick.direction':'in','legend.frameon':False,'lines.linewidth':1.15,'ps.fonttype':42,'axes.formatter.useoffset':False})
def panel(proj=None):
    f=plt.figure(figsize=(3.72,2.65))
    a=f.add_subplot(projection=proj)
    f.subplots_adjust(.18,.19,.965,.945)
    if proj:
        f.subplots_adjust(.06,.09,.96,1.08)
        a.grid(False)
        a.set_box_aspect((1.3,1.3,1),zoom=.88)
        for axis in [a.xaxis,a.yaxis,a.zaxis]:
            axis.pane.set_facecolor('white');axis.pane.set_alpha(1);axis.pane.set_edgecolor('#cccccc')
            axis.set_major_locator(MaxNLocator(4));axis.set_tick_params(pad=-2,labelsize=8)
        a.view_init(25,-54)
    return a
def save(a,n,letter=''):
    for label in [a.xaxis.label,a.yaxis.label]:
        label.set_fontstyle('italic')
    fig=a.figure;name='Fig'+str(n)+letter
    fig.savefig(eps/(name+'.eps'),format='eps',dpi=300)
    fig.savefig(png/(name+'.png'),dpi=300)
    im=Image.open(png/(name+'.png')).convert('RGB')
    im.save(tif/(name+'.tif'),compression='tiff_lzw',dpi=(300,300))
    plt.close(fig)
def addkey(a,cols=1,loc='best'):
    a.legend(loc=loc,ncols=cols,handlelength=1.5,handletextpad=.4,columnspacing=.85,borderpad=.3,labelspacing=.28)
def empirical():
    data=pd.read_csv('italy/empirical/validation_05/predictions.csv',parse_dates=['date'])
    for j,w in enumerate(['spring','autumn']):
        m=data[data.wave==w]
        for k,y in enumerate(['cases','occupancy']):
            a=panel()
            for name,c,fill,l in [('smooth_limited',red,'#ffdfdf','Capacity-dependent'),('smooth_linear',blue,'#dedeff','Linear')]:
                a.fill_between(m.date,m[f'{name}_p10_{y}']/1000,m[f'{name}_p90_{y}']/1000,color=fill,zorder=0)
                a.plot(m.date,m[f'{name}_{y}']/1000,color=c,label=l)
            lo=np.maximum(*[m[f'smooth_{x}_p10_{y}']/1000 for x in ['limited','linear']])
            hi=np.minimum(*[m[f'smooth_{x}_p90_{y}']/1000 for x in ['limited','linear']])
            a.fill_between(m.date,lo,hi,where=hi>=lo,color='#e6dbec',zorder=1)
            a.scatter(m.date,m[y]/1000,c=grey,s=6,label='Observed',zorder=4)
            a.axvline(m[m.split=='train'].date.iloc[-1],lw=.8,color=grey)
            a.xaxis.set_major_locator(mdates.DayLocator(interval=14));a.xaxis.set_major_formatter(mdates.DateFormatter('%d %b'))
            a.set(ylabel=('New cases' if k==0 else 'Occupied beds')+' (thousands)',xlabel='Date in 2020')
            a.set_ylim(bottom=0,top=a.get_ylim()[1]*1.40);addkey(a,1,'upper left');save(a,2,'ABCD'[2*k+j])
    data=pd.read_csv('italy/rolling/metrics.csv')
    m=data[data.model=='smooth_limited'].merge(data[data.model=='smooth_linear'],on=['wave','origin','reporting_fraction'],suffixes=('_l','_u'),validate='many_to_one')
    for l,y in zip('AB',['cases','occupancy']):
        a=panel();a.figure.subplots_adjust(left=.27)
        labs=[]
        for j,((wave,origin),z) in enumerate(m.groupby(['wave','origin'],sort=False)):
            labs.append(wave.capitalize()+' '+str(origin)+' d')
            for k,(rho,group) in enumerate(z.groupby('reporting_fraction')):
                a.scatter(group[f'rmse_{y}_l']/group[f'rmse_{y}_u'],[j+(k-1)*.2]*len(group),color=[blue,red,violet][k],marker='os^'[k],s=15,label=f'{rho:.2f}' if j==0 else None)
        a.set_yticks(range(6),labs);a.set_ylim(5.55,-1.65);a.set_xscale('log');a.axvline(1,color=grey,lw=.65,zorder=0)
        a.set_xlabel(('Case' if l=='A' else 'Occupancy')+' RMSE ratio')
        vals=[1,1.1,1.2,1.3,1.4] if l=='A' else [.1,.2,.5,1,2,5,10]
        a.set_xticks([v for v in vals if a.get_xlim()[0]<=v<=a.get_xlim()[1]],[str(v) for v in vals if a.get_xlim()[0]<=v<=a.get_xlim()[1]])
        a.xaxis.set_minor_formatter(NullFormatter());addkey(a,3,'upper center');save(a,3,l)
    e=pd.read_csv('italy/empirical/feasible_06/policies.csv');s=pd.read_csv('italy/results/policy_sensitivity.csv')
    for l,(w,g) in zip('ABCD',[(w,g) for w in ['spring','autumn'] for g in [.04,.09]]):
        a=panel();a.figure.subplots_adjust(left=.30)
        for j,(pol,c) in enumerate(zip(['prevention_only','beds_only','joint'],[blue,red,violet])):
            x=e[(e.wave==w)&(e.budget==g)&(e.policy==pol)&(e.bed_weight==1)].reduction
            z=s[(s.wave==w)&(s.budget==g)&(s.policy==pol)].reduction
            a.hlines(j,*np.quantile(z,[.1,.9]),color=c,lw=2);a.plot(x,[j],'o',ms=5,color=c)
        a.set_yticks(range(3),['Prevention only','Beds only','Joint']);a.set(xlabel='Burden reduction (%)',xlim=(-3,83),ylim=(2.55,-.55));a.axvline(0,color=grey,lw=.65);save(a,16,l)

fig,ax=plt.subplots(figsize=(7.2,2.65))
fig.subplots_adjust(0,0,1,1)
ax.set(xlim=(-1.45,10.65),ylim=(-2.35,2.15));ax.axis('off')
for x,l in zip([0,3,6,9],'SEIH'):
    ax.add_patch(Rectangle((x-.47,-.43),.94,.86,facecolor='#eaf2fa',edgecolor=blue,lw=1.3))
    ax.text(x,0,'$'+l+'$',ha='center',va='center',fontsize=12)
    ax.annotate('',(x,-1.28),(x,-.43),arrowprops={'arrowstyle':'->','color':grey})
    ax.text(x,-1.51,[r'$\mu S$',r'$\mu E$',r'$(\mu+\mu_i)I$',r'$(\mu+\xi\mu_i)H$'][int(x/3)],ha='center',fontsize=11)
for x,y,l in [(-1.4,-.47,r'$\Lambda$'),(.47,2.53,r'$\beta(1-e_mp_m)SI$'),(3.47,5.53,r'$\sigma E$'),(6.47,8.53,r'$\kappa(H_b-H)I$')]:
    ax.annotate('',(y,0),(x,0),arrowprops={'arrowstyle':'->','color':grey})
    ax.text((x+y)/2,.2,l,ha='center',fontsize=10)
for x,y,end,l in [(6,1.02,.18,'$rI$'),(9,1.65,-.18,'$r_hH$')]:
    ax.plot([x,x,end],[.43,y,y],color=red)
    ax.annotate('',(end,.43),(end,y+.04),arrowprops={'arrowstyle':'->','color':red})
    ax.text(x/2,y+.08,l,ha='center',color=red,fontsize=10)
save(ax,1)

def panels(r,c,*args,**kw):
    ax=np.array([panel() for _ in range(r*c)]).reshape(r,c)
    return None,ax if r>1 else ax[0]
def export(ax,n):
    for a,l in zip(ax.flat,'ABCDEF'):
        a.set_ylabel(a.get_ylabel() or ax.flat[0].get_ylabel())
        if n==9:
            a.set_xlabel('Time (days)');addkey(a,2,'upper right')
        if n==12:a.set_ylim(0,860);addkey(a,2,'upper center')
        if n in [13,14]:
            a.set_ylim(0,82 if n==13 else 360);addkey(a,3 if n==13 else 1,'upper right')
        if n==15:
            a.set_xlabel('Time (days)');a.set_ylabel(ax['ABCDEF'.index(l)//2,0].get_ylabel())
            a.set_ylim(0,a.get_ylim()[1]*1.45);addkey(a,2,'upper left')
        if n==17:addkey(a,1,'upper left')
        save(a,n,l)
cfg=json.loads((root/'campaign/data/configuration.json').read_text())['parameters']
f,*_=model(.0014,cfg)
fig,ax=panels(2,2,4.8,sharex=True)
records=[]
for j in range(2):
    for v,col,ls in zip([.3,.6,.9,1] if j==0 else [.2,.46,.7,1],[mb,mo,mg,mp],['-']*4):
        em,p=(v,.46) if j==0 else (.5,v)
        k=.001455*(1-em*p)
        sol=solve_ivp(lambda t,y:f(y,k),(0,100),[1000,50,20,10],method='DOP853',t_eval=np.linspace(0,100,401),rtol=1e-10,atol=1e-12)
        assert sol.success and sol.y.min()>=0 and sol.y[3].max()<=100
        records.extend([[j,em,p,t,*x] for t,x in zip(sol.t,sol.y.T)])
        for a,y in zip(ax[j],sol.y[2:]):
            a.plot(sol.t,y,color=col,ls=ls,lw=1.3,label=('$e_m$' if not j else '$p_m$')+f' = {v:g}')
            a.set_xlim(0,100)
    for a,lab in zip(ax[j],['Infectious','Hospitalized']):
        a.set_ylabel('$I$' if lab=='Infectious' else '$H$');a.set_ylim(0,a.get_ylim()[1]*1.37)
    ax[j,0].legend(frameon=False,ncols=2,loc='upper right')
for a in ax[1]:a.set_xlabel('Time (model days)')
export(ax,9)
# pd.DataFrame(records,columns=['row','efficacy','coverage','time','S','E','I','H']).to_csv(target/'mask_paths.csv',index=False,float_format='%.9g')
fig,ax=panels(1,3,2.7)
for a,(x,y,X,Y,labx,laby) in zip(ax,[(0,0,1,200,'Mask efficacy','Beds'),(0,0,.00065,1,'Transmission (×10$^{-3}$)','Mask efficacy'),(0,0,.00065,200,'Transmission (×10$^{-3}$)','Beds')]):
    u,v=np.meshgrid(np.linspace(x,X,201),np.linspace(y,Y,201))
    beta,em,beds=(.0004,u,v) if X==1 else ((u,v,100) if Y==1 else (u,.5,v))
    R=1500*.8*beta*(1-.46*em)/(.81*(.281+.0014*beds))
    from matplotlib.colors import LinearSegmentedColormap
    cmap=LinearSegmentedColormap.from_list('levels',['#38299c','#444bf0','#247dea','#05a4cc','#13bca3','#70bf69','#e6b633','#fbe91a'])
    horiz=u if X==1 else u*1000
    levels=np.linspace(R.min(),R.max(),16)
    a.contourf(horiz,v,R,levels,cmap=cmap)
    c=a.contour(horiz,v,R,levels[1:-1:2],colors='k',linewidths=.42)
    places=[]
    for val,paths in zip(c.levels,c.allsegs):
        if abs(val-1)<.075 or not len(paths):continue
        line=max(paths,key=len)
        if len(line)<2:continue
        xx,yy=(line/[horiz.max(),v.max()]).T
        keep=(xx>.105)&(xx<.895)&(yy>.135)&(yy<.865)
        if keep.sum()>12:places.append(tuple(line[keep][keep.sum()//2]))
    if places:a.clabel(c,fontsize=8,inline=True,fmt='%.2f',inline_spacing=2,manual=places)
    level=a.contour(horiz,v,R,[1],colors=[grey],linewidths=1.65)
    one=level.allsegs[0][0]
    a.clabel(level,manual=[tuple(one[len(one)//3])],fontsize=9,fmt='1',inline_spacing=3)
    a.set(xlabel=labx,ylabel=laby)
export(ax,10)
d=pd.read_csv(root/'campaign/data/pulse_summary.csv')
fig,ax=panels(1,3,2.4,sharey=True)
for a,(b,m) in zip(ax,d.groupby('beds')):
    y=m.pivot(index='pulse_coverage',columns='pulse_duration',values='n_elimination')
    a.imshow(y,origin='lower',aspect='auto',cmap='Blues',vmin=0,vmax=3.4)
    a.set_xticks(range(6),y.columns);a.set_yticks(range(4),[46,65,85,100]);a.set_xlabel('Duration (model days)')
    for (i,j),n in np.ndenumerate(y.values):a.text(j,i,str(n),ha='center',va='center',color='white' if n>1 else grey)
ax[0].set_ylabel('Coverage (%)');export(ax,11)
d=pd.read_csv(root/'campaign/data/pulse_runs.csv').query('seed_factor == 1')
fig,ax=panels(1,3,2.7,sharey=True)
for a,(b,m) in zip(ax,d.groupby('beds')):
    for k,col,shape in [('elimination',blue,'o'),('persistent',red,'^')]:
        q=m[m.outcome==k]
        a.scatter(q.additional_coverage_days,q.cumulative_infections_365,s=21,marker=shape,color=col,label=k.capitalize())
    a.set_xlabel('Added coverage (fraction-days)')
ax[0].set_ylabel('New exposures over 365 days');export(ax,12)
d=pd.read_csv(root/'extension/run1/release.csv')
for n in [13,14]:
    fig,ax=panels(1,3,2.8,sharey=True)
    for a,(cov,m) in zip(ax,d.groupby('coverage')):
        lines=[('switch_upper','0.9',.9),('switch_upper','1',1),('switch_upper','1.1',1.1)] if n==13 else [('original_time','Original bound',1),('sharper_time','Sharper bound',1),('switch_upper','Numerical transition',1)]
        for (key,lab,v),col,marker in zip(lines,[blue,red,grey],['o','s','^']):
            q=m[m.seed==v];a.plot(q.beds,q[key],marker=marker,ms=4,color=col,label=lab,lw=1.3)
        a.set_xticks([99,100,101]);a.set(xlim=(98.8,101.2),xlabel='Hospital beds',ylim=(0,65 if n==13 else 295))
    ax[0].set_ylabel('Duration (model days)');export(ax,n)
pol=json.loads((root/'italy/empirical/feasible_06/policies.json').read_text())
d=pd.read_csv(root/'italy/results/matched_policy_trajectories.csv')
fig,ax=panels(3,2,6.7)
for j,w in enumerate(['spring','autumn']):
    for name,color,ls,lab in zip(['none','uniform','beds_only','joint'],[grey,mp,red,blue],['--','-','-','-'],['Baseline','Uniform prevention','Beds only','Joint']):
        p=next(x for x in pol if x['wave']==w and x['budget']==.04 and x['bed_weight']==1 and x['policy']==name)
        q=d[(d.wave==w)&(d.policy==name)]
        if name in ['uniform','joint']:ax[0,j].stairs(np.array(p['prevention'])*100,np.arange(7)*7,baseline=None,label=lab,color=color,ls=ls,lw=1.6)
        for a,key in zip(ax[1:,j],['infectious','occupancy']):
            a.plot(q.day,q[key]/1000,color=color,ls=ls,lw=1.4,label=lab)
    for a in ax[:,j]:a.set(xlim=(0,42),xticks=range(0,43,7));a.set_ylim(bottom=0)
    ax[-1,j].set_xlabel('Time (days)')
for a,l in zip(ax[:,0],['Prevention (%)','Infectious (thousands)','Occupied beds (thousands)']):a.set_ylabel(l)
export(ax,15)
d=pd.read_csv(root/'extension/run1/prices.csv',dtype={'draw':str})
fig,ax=panels(1,2,3.0)
for j,w in enumerate(['spring','autumn']):
    a=ax[j]
    for g,col in zip([.04,.09],[blue,red]):
        m=d[(d.wave==w)&(d.g==g)]
        v=m[m.draw=='primary'].break_even.iloc[0]
        lo,hi=m[m.draw!='primary'].break_even.quantile([.1,.9])
        x=np.geomspace(.0005,.05,200)
        a.fill_between(x,x/hi,x/lo,color='#dedeff' if g==.04 else '#ffdfdf',zorder=0)
        if g==.04:low1,high1=x/hi,x/lo
        else:
            l,h=np.maximum(low1,x/hi),np.minimum(high1,x/lo)
            a.fill_between(x,l,h,where=h>=l,color='#e6dbec',zorder=1)
        a.loglog(x,x/v,color=col,ls='-',label=f'g = {g:.2f}')
        a.scatter(v,1,s=24,color=col,zorder=6)
    a.axhline(1,color=grey,ls='-',lw=1);a.set(xlabel='Relative unit price of beds',ylim=(.01,100),xlim=(.0005,.05))
ax[0].set_ylabel('Average cost ratio (beds / prevention)')
export(ax,17)


empirical()
for n in [1,2,3,*range(9,18)]:
    files=sorted([p for p in png.glob(f'Fig{n}*.png') if len(p.stem)==len(f'Fig{n}')+(n!=1)])
    assert len(files)==[1,4,2,2,2,4,4,4,4,3,3,3,3,3,6,4,2][n-1]
    if n==1:canvas=Image.open(files[0]).convert('RGB')
    else:
        canvas=Image.new('RGB',(2232,837*((len(files)+1)//2)),'white')
        font=ImageFont.truetype(font_manager.findfont('Arial'),44)
        pen=ImageDraw.Draw(canvas)
        for j,file in enumerate(files):
            im=Image.open(file).convert('RGB')
            x,y=(558 if len(files)==3 and j==2 else j%2*1116),j//2*837
            canvas.paste(im,(x,y+42))
            pen.text((x+16,y),'ABCDEF'[j],font=font,fill='black')
    canvas.save(target/'figure_previews'/f'Fig{n}.png',dpi=(300,300))
    canvas.save(target/'figure_uploads'/f'Fig{n}.tif',compression='tiff_lzw',dpi=(300,300))

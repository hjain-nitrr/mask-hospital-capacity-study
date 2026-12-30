"""Create publication panels from the archive. Run from repository root."""
from pathlib import Path
import sys,json,subprocess,shutil,tempfile
import numpy as np,pandas as pd
from scipy.integrate import solve_ivp
from PIL import Image,ImageDraw,ImageFont
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
import render_plos_results as old
from dynamics.hopf_checks import model
from matplotlib import pyplot as plt, font_manager
from matplotlib.patches import FancyArrowPatch, Rectangle
plt.rcParams.update({'font.family':'Arial','font.size':9,'mathtext.fontset':'stix','axes.grid':False,'legend.fontsize':8})
target=Path(sys.argv[1])
png=target/'figure_previews';tif=target/'figure_uploads'
for folder in [png,tif]:folder.mkdir(parents=True,exist_ok=True)
blue,red,green,grey=old.BLUE,old.ORANGE,old.GREEN,'#38404A'
def tune(fig,name,folders):
    if name=='Fig5' and len(fig.axes)==2:
        a,b=fig.axes
        a.set_xticks([1,1.1,1.2,1.3,1.4],['1.0','1.1','1.2','1.3','1.4'])
        a.minorticks_off()
        b.get_legend().remove()
        fig.legend(*b.get_legend_handles_labels(),ncols=3,loc='outside upper center',frameon=False,title='Reporting fraction')
    if name=='Fig4' and len(fig.axes)==4:
        a=fig.axes[0];a.get_legend().remove()
        fig.legend(*a.get_legend_handles_labels(),ncols=3,loc='outside upper center',frameon=False)
    if name=='Fig1' and len(fig.axes)==4:
        for a in fig.axes:
            for v in a.texts:v.set_position((.02,1.10))
    _save(fig,name,folders)
_save=old.save
old.save=tune
def save(fig,n):old.save(fig,'Fig'+str(n),(png,tif))
def panels(r,c,height,**kw):return plt.subplots(r,c,figsize=(7.15,height),layout='constrained',**kw)
def tags(axes):
    for a,l in zip(axes.flat,'ABCDEFGH'):a.text(.01,1.045,l,transform=a.transAxes,weight='bold')
def legend(ax,n=2):ax.legend(frameon=False,ncols=n,loc='best')
def topkey(fig,ax,n):
    h,l=ax.get_legend_handles_labels()
    fig.legend(h,l,ncols=n,loc='outside upper center',frameon=False)
with tempfile.TemporaryDirectory() as temp:
    t=Path(temp)
    old.primary_fit((t,t));old.rolling((t,t),t);old.dynamics((t,t));old.policy((t,t),t)
    for j,n in [(4,2),(5,3),(1,8),(6,16)]:
        for ext,d in [('png',png),('tif',tif)]:shutil.copy(t/f'Fig{j}.{ext}',d/f'Fig{n}.{ext}')
    groups=['forwardfinal backwardfinal','hopffinal homoclinicfinal','equilibriumk00039 LCbifurcation3d limitcycler01009 limitcycle110','equik001 3d_k001 Lc_r0_075 LC_r0_112']
    for n,names in enumerate(groups,4):
        pics=[]
        for s in names.split():
            pdf=target/'original_panels'/(s+'-eps-converted-to.pdf')
            if not pdf.exists():
                pdf=t/(s+'.pdf')
                subprocess.run(['epstopdf',str(root/'legacy'/(s+'.eps')),'--outfile='+str(pdf)],check=True)
            subprocess.run(['pdftoppm','-singlefile','-png','-scale-to','1080',str(pdf),str(t/s)],check=True)
            pics.append(Image.open(t/(s+'.png')).convert('RGB'))
        h=max(p.height for p in pics)+55
        canvas=Image.new('RGB',(2220,h*(len(pics)//2)),'white')
        pen=ImageDraw.Draw(canvas)
        font=ImageFont.truetype(font_manager.findfont(font_manager.FontProperties(family='Arial',weight='bold')),42)
        for j,pic in enumerate(pics):
            x=j%2*1110;y=j//2*h
            canvas.paste(pic,(x+12,y+48+(h-55-pic.height)//2))
            pen.text((x+12,y),'ABCD'[j],font=font,fill='black')
        canvas.save(png/f'Fig{n}.png',dpi=(300,300))
        canvas.save(tif/f'Fig{n}.tif',compression='tiff_lzw',dpi=(300,300))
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
    ax.plot([x,x,end],[.43,y,y],color=green)
    ax.annotate('',(end,.43),(end,y+.04),arrowprops={'arrowstyle':'->','color':green})
    ax.text(x/2,y+.08,l,ha='center',color=green,fontsize=10)
save(fig,1)
cfg=json.loads((root/'campaign/data/configuration.json').read_text())['parameters']
f,*_=model(.0014,cfg)
fig,ax=panels(2,2,4.8,sharex=True)
records=[]
for j in range(2):
    for v,col,ls in zip([.3,.6,.9,1] if j==0 else [.2,.46,.7,1],[grey,red,blue,green],['-','--','-.',':']):
        em,p=(v,.46) if j==0 else (.5,v)
        k=.001455*(1-em*p)
        sol=solve_ivp(lambda t,y:f(y,k),(0,100),[1000,50,20,10],method='DOP853',t_eval=np.linspace(0,100,401),rtol=1e-10,atol=1e-12)
        assert sol.success and sol.y.min()>=0 and sol.y[3].max()<=100
        records.extend([[j,em,p,t,*x] for t,x in zip(sol.t,sol.y.T)])
        for a,y in zip(ax[j],sol.y[2:]):
            a.plot(sol.t,y,color=col,ls=ls,lw=1.3,label=('$e_m$' if not j else '$p_m$')+f' = {v:g}')
            a.set_xlim(0,100)
    for a,lab in zip(ax[j],['Infectious','Hospitalized']):
        a.set_ylabel(lab+' (people)');a.set_ylim(0,a.get_ylim()[1]*1.37)
    ax[j,0].legend(frameon=False,ncols=2,loc='upper right')
for a in ax[1]:a.set_xlabel('Time (model days)')
tags(ax);save(fig,9)
pd.DataFrame(records,columns=['row','efficacy','coverage','time','S','E','I','H']).to_csv(target/'mask_paths.csv',index=False,float_format='%.9g')
fig,ax=panels(1,3,2.7)
for a,(x,y,X,Y,labx,laby) in zip(ax,[(0,0,1,200,'Mask efficacy','Beds'),(0,0,.00065,1,'Transmission (×10$^{-3}$)','Mask efficacy'),(0,0,.00065,200,'Transmission (×10$^{-3}$)','Beds')]):
    u,v=np.meshgrid(np.linspace(x,X,201),np.linspace(y,Y,201))
    beta,em,beds=(.0004,u,v) if X==1 else ((u,v,100) if Y==1 else (u,.5,v))
    R=1500*.8*beta*(1-.46*em)/(.81*(.281+.0014*beds))
    a.contourf(u if X==1 else u*1000,v,R,[0,1,10],colors=['#c6e6e4','#f7d6c7'])
    a.contour(u if X==1 else u*1000,v,R,[1],colors=[grey])
    a.set(xlabel=labx,ylabel=laby)
tags(ax);save(fig,10)
d=pd.read_csv(root/'campaign/data/pulse_summary.csv')
fig,ax=panels(1,3,2.4,sharey=True)
for a,(b,m) in zip(ax,d.groupby('beds')):
    y=m.pivot(index='pulse_coverage',columns='pulse_duration',values='n_elimination')
    a.imshow(y,origin='lower',aspect='auto',cmap='Blues',vmin=0,vmax=3.4)
    a.set_xticks(range(6),y.columns);a.set_yticks(range(4),[46,65,85,100]);a.set_xlabel('Duration (model days)')
    for (i,j),n in np.ndenumerate(y.values):a.text(j,i,str(n),ha='center',va='center',color='white' if n>1 else grey)
ax[0].set_ylabel('Coverage (%)');tags(ax);save(fig,11)
d=pd.read_csv(root/'campaign/data/pulse_runs.csv').query('seed_factor == 1')
fig,ax=panels(1,3,2.7,sharey=True)
for a,(b,m) in zip(ax,d.groupby('beds')):
    for k,col,shape in [('elimination',blue,'o'),('persistent',red,'^')]:
        q=m[m.outcome==k]
        a.scatter(q.additional_coverage_days,q.cumulative_infections_365,s=21,marker=shape,color=col,label=k.capitalize())
    a.set_xlabel('Added coverage (fraction-days)')
ax[0].set_ylabel('New exposures over 365 days');tags(ax);topkey(fig,ax[0],2);save(fig,12)
d=pd.read_csv(root/'extension/run1/release.csv')
for n in [13,14]:
    fig,ax=panels(1,3,2.8,sharey=True)
    for a,(cov,m) in zip(ax,d.groupby('coverage')):
        lines=[('switch_upper','0.9',.9),('switch_upper','1',1),('switch_upper','1.1',1.1)] if n==13 else [('original_time','Original bound',1),('sharper_time','Sharper bound',1),('switch_upper','Numerical switch (upper end)',1)]
        for (key,lab,v),col,marker in zip(lines,[blue,red,green],['o','s','^']):
            q=m[m.seed==v];a.plot(q.beds,q[key],marker=marker,ms=4,color=col,label=lab,lw=1.3)
        a.set_xticks([99,100,101]);a.set(xlim=(98.8,101.2),xlabel='Hospital beds',ylim=(0,65 if n==13 else 295))
    ax[0].set_ylabel('Duration (model days)');tags(ax);topkey(fig,ax[0],3);save(fig,n)
pol=json.loads((root/'italy/empirical/feasible_06/policies.json').read_text())
d=pd.read_csv(root/'italy/results/matched_policy_trajectories.csv')
fig,ax=panels(3,2,6.7)
for j,w in enumerate(['spring','autumn']):
    for name,color,ls,lab in zip(['none','uniform','beds_only','joint'],[grey,green,red,blue],['-','-.',':','--'],['Baseline','Uniform prevention','Beds only','Joint']):
        p=next(x for x in pol if x['wave']==w and x['budget']==.04 and x['bed_weight']==1 and x['policy']==name)
        q=d[(d.wave==w)&(d.policy==name)]
        if name in ['uniform','joint']:ax[0,j].stairs(np.array(p['prevention'])*100,np.arange(7)*7,baseline=None,color=color,ls=ls,lw=1.6)
        for a,key in zip(ax[1:,j],['infectious','occupancy']):
            a.plot(q.day,q[key]/1000,color=color,ls=ls,lw=1.4,label=lab)
    for a in ax[:,j]:a.set(xlim=(0,42),xticks=range(0,43,7));a.set_ylim(bottom=0)
    ax[-1,j].set_xlabel('Time (days)')
for a,l in zip(ax[:,0],['Prevention (%)','Infectious (thousands)','Occupied beds (thousands)']):a.set_ylabel(l)
tags(ax);topkey(fig,ax[1,0],4);save(fig,15)
d=pd.read_csv(root/'extension/run1/prices.csv',dtype={'draw':str})
fig,ax=panels(1,2,3.0)
for j,w in enumerate(['spring','autumn']):
    a=ax[j]
    for g,col in zip([.04,.09],[blue,red]):
        m=d[(d.wave==w)&(d.g==g)]
        v=m[m.draw=='primary'].break_even.iloc[0]
        lo,hi=m[m.draw!='primary'].break_even.quantile([.1,.9])
        x=np.geomspace(.0005,.05,200)
        a.fill_between(x,x/hi,x/lo,color=col,alpha=.13)
        a.loglog(x,x/v,color=col,ls='-' if g==.04 else '--',label=f'g = {g:.2f}')
        a.scatter(v,1,s=24,color=col)
    a.axhline(1,color=grey,ls=':',lw=1);a.set(xlabel='Relative unit price of beds',ylim=(.01,100),xlim=(.0005,.05))
ax[0].set_ylabel('Average cost ratio (beds / prevention)')
tags(ax);topkey(fig,ax[0],2);save(fig,17)


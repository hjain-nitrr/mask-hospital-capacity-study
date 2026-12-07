import csv,argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch
from matplotlib.lines import Line2D

ROOT=Path(__file__).resolve().parent.parent
parser=argparse.ArgumentParser();parser.add_argument('--data',type=Path);parser.add_argument('--output',type=Path);args=parser.parse_args()
OUT=args.output or ROOT/'new_figures'
OUT.mkdir(parents=True,exist_ok=True)
DATA=args.data or ROOT/'new_study_data'
def read(name):
    with (DATA/name).open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def boxed(ax):
    for spine in ax.spines.values():spine.set_visible(True);spine.set_linewidth(.9);spine.set_color('black')
    ax.grid(False);ax.set_title('');ax.tick_params(direction='in',top=True,right=True)

plt.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','DejaVu Serif'],
 'mathtext.fontset':'stix','font.size':12,'axes.linewidth':.9,'axes.grid':False,'savefig.dpi':360})
runs=read('pulse_runs.csv');summary=read('pulse_summary.csv');beds=sorted({float(x['beds']) for x in runs})

def panel(ax,bed):
    rr=[r for r in summary if float(r['beds'])==bed]
    ps=sorted({float(r['pulse_coverage']) for r in rr});ds=sorted({float(r['pulse_duration']) for r in rr})
    M=np.full((len(ds),len(ps)),np.nan)
    for r in rr:M[ds.index(float(r['pulse_duration'])),ps.index(float(r['pulse_coverage']))]=float(r['fraction_elimination'])
    im=ax.imshow(M,origin='lower',vmin=0,vmax=1,cmap='YlGnBu',aspect='auto',interpolation='nearest')
    ax.set_xticks(range(len(ps)),[f'{100*p:.0f}' for p in ps]);ax.set_yticks(range(len(ds)),[f'{d:g}' for d in ds])
    for i in range(len(ds)):
        for j in range(len(ps)):ax.text(j,i,f'{M[i,j]:.2f}',ha='center',va='center',fontsize=11,color='white' if M[i,j]>.6 else '#172b36')
    ax.set_xlabel('Mask coverage (%)');ax.set_ylabel('Duration (model days)');boxed(ax)
    return im

for bed in beds:
    fig,ax=plt.subplots(figsize=(3.6,3.5),constrained_layout=True)
    im=panel(ax,bed);bar=fig.colorbar(im,ax=ax,pad=.025,fraction=.055,ticks=[0,.5,1]);bar.ax.tick_params(labelsize=10);bar.set_label('DFE fraction',fontsize=11)
    fig.savefig(OUT/f'pulse_success_beds{int(bed)}.png');plt.close(fig)

# Preserve the earlier new combined filename too, now using the requested style.
fig,axes=plt.subplots(1,len(beds),figsize=(10.8,3.5),constrained_layout=True)
for ax,bed in zip(axes,beds):im=panel(ax,bed)
bar=fig.colorbar(im,ax=list(axes),pad=.02,fraction=.025,ticks=[0,.5,1]);bar.set_label('DFE fraction')
fig.savefig(OUT/'pulse_success_map.png');plt.close(fig)

fig,ax=plt.subplots(figsize=(6.6,4.2),constrained_layout=True)
markers=['o','s','^']
for j,bed in enumerate(beds):
    rr=[r for r in runs if float(r['beds'])==bed and abs(float(r['seed_factor'])-1)<1e-10]
    for state,color in [('persistent','#c65b42'),('elimination','#167d8d')]:
        ss=[r for r in rr if r['outcome']==state]
        ax.scatter([float(r['additional_coverage_days']) for r in ss],[float(r['cumulative_infections_365']) for r in ss],marker=markers[j],s=37,c=color,edgecolors='black',linewidths=.35)
ax.set_xlabel('Additional coverage $\\times$ duration (fraction-days)')
ax.set_ylabel('Cumulative new infections')
handles=[Line2D([],[],marker='o',ls='',color=c,label=s) for s,c in [('Persistent','#c65b42'),('Approaches DFE','#167d8d')]]
handles += [Line2D([],[],marker=markers[j],ls='',color='#344c5d',label=f'{bed:g} beds') for j,bed in enumerate(beds)]
ax.legend(handles=handles,frameon=False,fontsize=9,ncol=2);boxed(ax)
fig.savefig(OUT/'campaign_effort_and_burden.png');plt.close(fig)

# Fresh scientific schematic for the approved four-state interpretation.
fig,ax=plt.subplots(figsize=(9,3.7));ax.set_xlim(-1.4,8.4);ax.set_ylim(-1.6,2.1);ax.axis('off')
positions={'S':(0,0),'E':(2.4,0),'I':(4.8,0),'H':(7.2,0)}
for name,(x,y) in positions.items():
    ax.add_patch(FancyBboxPatch((x-.42,y-.33),.84,.66,boxstyle='round,pad=.05',facecolor='#eef3f8',edgecolor='black',linewidth=1.2));ax.text(x,y,f'${name}$',ha='center',va='center',fontsize=19)
def arrow(a,b,text,xy,rad=0):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=13,linewidth=1.1,color='black',connectionstyle=f'arc3,rad={rad}'))
    ax.text(*xy,text,ha='center',va='center',fontsize=13)
arrow((-1.25,0),(-.48,0),'$\\Lambda$',(-.9,.25))
arrow((.48,0),(1.92,0),'$\\beta(1-e_mp_m)SI$',(1.2,-.28))
arrow((2.88,0),(4.32,0),'$\\sigma E$',(3.6,-.28))
arrow((5.28,0),(6.72,0),'$\\kappa(H_b-H)I$',(6,-.28))
arrow((4.65,.38),(.2,.38),'$rI$',(2.4,1.25),.32)
arrow((7.1,.4),(-.2,.4),'$r_hH$',(3.5,1.95),.40)
for name,lab in [('S','$\\mu S$'),('E','$\\mu E$'),('I','$(\\mu+\\mu_i)I$'),('H','$(\\mu+\\xi\\mu_i)H$')]:
    x,y=positions[name];arrow((x,-.39),(x,-1.08),lab,(x,-1.35))
fig.savefig(OUT/'model_four_state.png',bbox_inches='tight',pad_inches=.08);plt.close(fig)
print('Created six title-free, grid-free PNG assets, including the corrected schematic.')

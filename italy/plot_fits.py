"""Regenerate manuscript plots from the archived numerical outputs."""
import argparse
import csv
import json
from datetime import date
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument('--fit', type=Path, default=Path('empirical/validation_05'))
parser.add_argument('--output', type=Path, default=Path('figures'))
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
fits = json.loads((args.fit/'results.json').read_text())['windows']
model_label = {'smooth_limited':'Limited beds', 'smooth_linear':'Linear admission'}
plt.rcParams.update({'axes.grid':False,'font.size':11,'savefig.dpi':300,'axes.formatter.useoffset':False})
with (args.fit/'predictions.csv').open() as stream:
    predictions = list(csv.DictReader(stream))
colors = {'smooth_limited':'#245a99','smooth_linear':'#9d3128'}
for wave in fits:
    rows = [row for row in predictions if row['wave']==wave]
    dates = [date.fromisoformat(row['date']) for row in rows]
    fig, axes = plt.subplots(2,1,sharex=True,figsize=(5.6,5.5),layout='constrained')
    for ax,key,label in zip(axes,['cases','occupancy'],['Reported new cases','Hospital occupancy']):
        def read(col):
            return np.array([float(row[col]) for row in rows])/1000
        obs = read(key)
        ax.scatter(dates[:42],obs[:42],s=10,c='black',label='Training',zorder=5)
        ax.scatter(dates[42:],obs[42:],s=18,facecolor='none',edgecolor='black',label='Later',zorder=5)
        for model, color in colors.items():
            ax.fill_between(dates,read(model+'_p10_'+key),read(model+'_p90_'+key),color=color,alpha=.12,lw=0)
            ax.plot(dates,read(model+'_'+key),color=color,ls='-' if model=='smooth_limited' else '--',label=model_label[model])
        ax.axvline(dates[41]+(dates[42]-dates[41])/2,lw=.8,ls=':',color='.4')
        ax.set_ylabel(label+' (thousands)')
        ax.set_ylim(bottom=0)
        ax.tick_params(direction='in',top=True,right=True)
    axes[0].legend(ncols=2,fontsize=8,frameon=False)
    axes[1].xaxis.set_major_locator(mdates.WeekdayLocator(interval=2))
    axes[1].xaxis.set_major_formatter(mdates.DateFormatter('%d %b'))
    axes[1].set_xlabel('Date (2020)')
    fig.savefig(args.output/f'italy_{wave}_fit.png')
    plt.close(fig)


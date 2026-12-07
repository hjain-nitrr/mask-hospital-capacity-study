"""Regenerate state-trajectory figures for the matched policy comparison."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import feasible_control


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--fits',type=Path,required=True)
    parser.add_argument('--policies',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    windows = json.loads(args.fits.read_text())['windows']
    records = json.loads(args.policies.read_text())
    styles = {'none':('No additional control','#30343b','-'),
              'uniform':('Uniform prevention','#2a7b5f','-.'),
              'beds_only':('Beds only','#ab452e',':'),
              'joint':('Joint candidate','#235a9b','--')}
    plt.rcParams.update({'font.size':10,'axes.grid':False,'savefig.dpi':300})
    data = []
    for wave,w in windows.items():
        fig, axes = plt.subplots(2,1,sharex=True,figsize=(5.2,5.1),layout='constrained')
        params = w['fits']['smooth_limited']['parameters']
        h0 = w['initial_occupancy']*feasible_control.base.SCALE
        for policy,(label,color,style) in styles.items():
            record = next(r for r in records if r['wave']==wave and r['budget']==.04 and
                          r['bed_weight']==1 and r['policy']==policy)
            schedule = np.array(record['prevention']+record['bed_fraction'])
            rows = []
            outcomes = feasible_control.simulate(params,h0,schedule,strict=True,trajectory=rows)
            assert abs(outcomes['burden']-record['burden'])<1e-6
            t,i,h = np.array(rows).T
            for axis, counts in zip(axes,[i,h]):
                axis.plot(t,counts/1000,color=color,ls=style,lw=1.35,label=label)
            data.extend([wave,policy,day,infectious,occupancy] for day,infectious,occupancy in rows)
        axes[0].set_ylabel('Infectious (thousands)')
        axes[1].set_ylabel('Occupied beds (thousands)')
        axes[1].set_xlabel('Days from initial observation')
        for axis in axes:
            axis.set_xlim(0,42)
            axis.set_ylim(bottom=0)
            axis.tick_params(direction='in',top=True,right=True)
        axes[0].legend(frameon=False,fontsize=7.3,ncols=2)
        fig.savefig(args.output/f'{wave}_policy_trajectories.png')
        plt.close(fig)
    with (args.output/'matched_policy_trajectories.csv').open('w',newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['wave','policy','day','infectious','occupancy'])
        writer.writerows(data)


if __name__ == '__main__':
    main()

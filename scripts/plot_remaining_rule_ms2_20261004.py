#!/usr/bin/env python3
"""Reproduce measured, unchanged MS2 peak plots with XML match overlays."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

P=Path('/data1/xiahy/software/LipidExplorer/docs/validation/remaining_rules_deep_20261004')
samples={s['id']:s for s in json.loads((P/'dataset/experimental_dataset.json').read_text())}
pairs={s['id']:s for s in json.loads((P/'measured_known_candidate_paired.json').read_text())}
colors={'measured':'#a7afb9','existing':'#c68619','new':'#167585'}
fig,axes=plt.subplots(2,1,figsize=(14,8),sharex=True,layout='constrained')
for ax,ident in zip(axes,('LM_412_R475','LM_405_R475')):
    sample=samples[ident];pair=pairs[ident];peaks=sample['payload']['ms2']
    maximum=max(p['intensity'] for p in peaks)
    def height(mass):
        peak=min(peaks,key=lambda p:abs(p['mz']-mass))
        assert abs(peak['mz']-mass)<1e-5
        return peak['intensity']/maximum*100
    ax.vlines([p['mz'] for p in peaks],0,[p['intensity']/maximum*100 for p in peaks],
              color=colors['measured'],linewidth=0.8)
    old_keys=set(pair['before']['matched_keys'])
    for match in pair['after']['matched']:
        mass=match['observed'];new=match['key'] not in old_keys;h=height(mass)
        ax.vlines(mass,0,h,color=colors['new' if new else 'existing'],linewidth=2.3 if new else 1.8)
        if new:
            ax.annotate(f'{mass:.4f}',(mass,h),xytext=(4,6),textcoords='offset points',
                        color=colors['new'],fontsize=10)
    ax.set_title(f"{pair['member']['R1']}: measured LIPID MAPS spectrum {ident.split('_')[1]}",fontsize=13)
    ax.text(0.98,0.96,f"Matched products: {pair['before']['matched_ions']} → {pair['after']['matched_ions']}",
            transform=ax.transAxes,ha='right',va='top',fontsize=11)
    ax.set_ylim(0,113);ax.set_xlim(45,350);ax.set_ylabel('Relative intensity (%)')
    ax.grid(axis='y',alpha=0.15);ax.set_axisbelow(True)
axes[-1].set_xlabel('m/z')
fig.suptitle('Fixed candidate, identical measured MS2: before/after XML (8 ppm)',fontsize=16)
fig.legend(handles=[Line2D([],[],color=colors['measured'],label='Measured peaks'),
    Line2D([],[],color=colors['existing'],linewidth=2,label='Previously matched product'),
    Line2D([],[],color=colors['new'],linewidth=2.3,label='Newly matched product')],
    loc='outside lower center',ncol=3,frameon=False)
for extension in ('png','svg'):
    fig.savefig(P/('measured_ms2_before_after.'+extension),dpi=180)
print('Measured MS2 plots saved',P)

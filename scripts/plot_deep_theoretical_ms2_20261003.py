#!/usr/bin/env python3
"""Export assigned synthetic stick spectra, visibly labelled as artificial."""
from __future__ import annotations
import sys
from pathlib import Path
ROOT=Path('/data1/xiahy/software')
sys.path[:0]=[str(ROOT),str(ROOT/'scripts')]
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from deep_theoretical_ms2_20261003 import OUT,read

def main():
    target=read(OUT/'independent_targeted_checks.json')
    isotopes=read(OUT/'isotope_assignment_counterexamples.json')
    select=[next(x for x in target if x['rule_number']==n and x['adduct']==ak and x['variant']=='only_independent_fragments')
            for n,ak in [(101,'-H'),(441,'-H'),(441,'+H')]]
    iso=next(x for x in isotopes if x['label']=='EETD11_219_AND_CO2_LOSS')
    panels=[]
    for r,title,note in zip(select,
            ['Rule 101: LPE(18:1), [M-H]-','Rule 441: LTD4, [M-H]-','Rule 441: LTE4, [M+H]+'],
            ['Missing ketene-loss head ion','Missing peptide-derived ions; gate rejects','301/189 exist, but existing gate rejects LTE4']):
        absent={round(x['mz'],6) for x in r['uncovered_independent_ions']}
        panels.append((title,note,[(x['mz'],x['intensity'],round(x['mz'],6) not in absent) for x in r['independent_ions']]))
    masses=[x['mz'] for x in iso['production_mz_targets']]
    panels.append(('Rule 506: 14,15-EET-d11, [M-H]-','219 minus CO2 predicts 175.1492; current key175 gives167.1441',
        [(x['mz'],800. if i==0 else 1000.,any(abs(x['mz']-m)<1e-4 for m in masses)) for i,x in enumerate(iso['independent_ions'])]))
    fig,axes=plt.subplots(2,2,figsize=(13,8),constrained_layout=True)
    present='#167c6b';missing='#c0443c'
    for ax,(title,note,ions) in zip(axes.flat,panels):
        maximum=max(i for m,i,matched in ions)
        for m,i,matched in ions:
            y=i/maximum*100
            ax.vlines(m,0,y,color=present if matched else missing,linewidth=2.5)
            ax.text(m,y+3,f'{m:.4f}',ha='center',va='bottom',fontsize=10)
        low=min(m for m,i,matched in ions)-8;high=max(m for m,i,matched in ions)+8
        if title.startswith('Rule 506'):
            ax.axvline(167.144138812,color='#697886',linestyle='--',linewidth=1.3)
            ax.text(167.144138812,40,'Current\n167.1441',ha='center',fontsize=9,color='#697886')
            low=161.
        ax.set_xlim(low,high);ax.set_ylim(0,118)
        ax.set_title(title+'\n'+note,fontsize=10.5,pad=10)
        ax.set_xlabel('m/z');ax.set_ylabel('Assigned relative intensity')
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',alpha=.18)
    fig.suptitle('Independent qualitative synthetic MS2 counterexamples\nIntensities are assigned; these are not acquired spectra',fontsize=15)
    handles=[Line2D([0],[0],color=present,lw=2,label='Current target present'),
             Line2D([0],[0],color=missing,lw=2,label='Current target absent')]
    axes[0,0].legend(handles=handles,loc='upper left',fontsize=8,frameon=False)
    for suffix in ['png','svg','pdf']:
        fig.savefig(OUT/('theoretical_ms2_counterexamples.'+suffix),dpi=180)
    plt.close(fig)
    print(str(OUT/'theoretical_ms2_counterexamples.png'))

if __name__=='__main__':main()

#!/usr/bin/env python3
"""Plot experimental MaR1 spectra with old/new matches; no simulated peaks."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT=Path(__file__).resolve().parents[1]
FOLDER=ROOT/'LipidExplorer/docs/validation/library_repair_20260930'


def plot():
    fig,axes=plt.subplots(2,2,figsize=(12,6.8),sharex=True,layout='constrained')
    for row,(sid,label) in enumerate([('LM_623','LIPID MAPS #623'),
                                    ('MSBNK-ISAS_Dortmund-IA000025','MassBank IA000025')]):
        for column,version in enumerate(['benchmark_before','benchmark_after']):
            data=json.loads((FOLDER/version/'predictions'/(sid+'.json')).read_text())
            source=data['reference']['payload'];peaks=source['ms2']
            result=next(r for r in data['prediction']['results'] if r['subclass_key']=='Maresin_1')
            base=max(p['intensity'] for p in peaks)
            peaks=[p for p in peaks if p['mz']>=80 and p['intensity']>=base*.01
                   and abs(p['mz']-source['precursor_mz'])>.02]
            matched=result['details']['matched'];bp=max(p['intensity'] for p in peaks)
            explained=lambda p:any(abs(p['mz']-m['theoretical_mz'])<=p['mz']*8e-6 for m in matched)
            covered=sum(p['intensity'] for p in peaks if explained(p))/sum(p['intensity'] for p in peaks)
            ax=axes[row,column]
            for p in peaks:
                good=explained(p);diagnostic=abs(p['mz']-250.121)<.003
                color='#3675a6' if good and diagnostic else '#24804a' if good else '#aeb8bf'
                ax.vlines(p['mz'],0,p['intensity']/bp*100,color=color,lw=1.3 if good else .9)
                if good and diagnostic:
                    ax.text(p['mz'],p['intensity']/bp*100+3,'250.121',ha='center',color=color,fontsize=9)
            ax.set_title(f'{label} | {"Original" if column==0 else "Repaired"} | explained {covered:.1%}',fontsize=10)
            ax.set_ylim(0,113);ax.set_xlim(80,355);ax.spines[['top','right']].set_visible(False)
            if column==0:ax.set_ylabel('Relative intensity (%)')
            if row==1:ax.set_xlabel('Experimental m/z')
            ax.grid(axis='y',alpha=.15)
    fig.suptitle('Maresin 1: paired explanation of two experimental reference spectra',fontsize=13)
    fig.legend(handles=[Line2D([0],[0],color='#aeb8bf',label='Unexplained'),
                        Line2D([0],[0],color='#24804a',label='Explained'),
                        Line2D([0],[0],color='#3675a6',label='Corrected existing 250.121 ion')],
               loc='outside lower center',ncol=3,frameon=False)
    for suffix in ('png','svg','pdf'):
        fig.savefig(FOLDER/('maresin_repair.'+suffix),dpi=180)
    plt.close(fig)


if __name__=='__main__':plot()

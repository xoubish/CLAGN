"""One-page, descriptive comparison for the December Palomar review."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from astropy.time import Time
from palomar_history_screen import OUT


def main():
    d=pd.read_csv(OUT/'line_epoch_envelopes.csv')
    fig,axes=plt.subplots(3,1,figsize=(10,9),layout='constrained')
    cases=[('P12124','Hb','Comparison case: Palomar overlaps the sampled range'),
           ('P14388','Hb','Weak-state case: broad Hβ needs a calibrated limit'),
           ('P15439','MgII','New lead: stronger Mg II relative to the continuum')]
    for ax,(name,line,title) in zip(axes,cases):
        q=d.loc[d.name.eq(name)&d.line.eq(line)].sort_values('mjd')
        for source,g in q.groupby('source'):
            pal=source=='NGPS';color='#d55e00' if pal else '#21618c'
            t=Time(g.mjd.to_numpy(),format='mjd').decimalyear
            y=g.ew.to_numpy();lo=g.ew_min.to_numpy();hi=g.ew_max.to_numpy()
            ax.errorbar(t,y,yerr=np.array([y-lo,hi-y]),fmt='*' if pal else 'o',
                        ms=13 if pal else 5,color=color,capsize=3,lw=1.3)
        p=q.loc[q.source.eq('NGPS')].iloc[-1]
        ax.axvline(Time(p.mjd,format='mjd').decimalyear,color='#d55e00',ls=':',lw=.8)
        label='Hβ' if line=='Hb' else 'Mg II'
        ax.set_title(f'{name} — {title}',loc='left',fontsize=11)
        ax.set_ylabel(f'Broad {label} EW [Å]')
        ax.set_ylim(bottom=0);ax.grid(alpha=.15)
        ax.set_xlabel('Observation year (UTC)')
        ax.ticklabel_format(axis='x',style='plain',useOffset=False)
    axes[0].legend(handles=[Line2D([],[],color='#21618c',marker='o',ls='',label='Earlier spectra'),
                           Line2D([],[],color='#d55e00',marker='*',ms=12,ls='',label='Palomar')],
                   loc='lower left',ncol=2,frameon=False,fontsize=9)
    fig.suptitle('Three starting cases for explaining the Palomar epoch',fontsize=15)
    fig.supxlabel('Bars show tested fit ranges, including conditional statistical ranges where available.\n'
                  'They are not uniform confidence intervals. P15439: model range only, primary calibration.\n'
                  'Equivalent width is line strength relative to its local continuum; it is not luminosity.',fontsize=9)
    for extension in ['png','pdf']:
        fig.savefig(OUT/f'first_three_histories.{extension}',dpi=160)
    plt.close(fig)


if __name__=='__main__':main()

"""Regenerate publication-resolution plots from saved results; no rerun needed."""
from pathlib import Path
import argparse,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,FuncFormatter,NullFormatter

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--results',default='results');ap.add_argument('--output',default='figures');args=ap.parse_args()
    root=Path(args.results);out=Path(args.output);out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.family':'serif','font.size':10,'axes.grid':True,'grid.alpha':.2})
    report=json.loads((root/'verification'/'verification.json').read_text(encoding='utf-8'))
    fig,axes=plt.subplots(1,3,figsize=(6.45,2.9),constrained_layout=True)
    for ax,name,xkey,title in zip(axes,['closed_exact_time','manufactured_time','manufactured_space'],['dt','dt','h'],['Closed-system exact solution','Manufactured time test','Manufactured space test']):
        rows=report[name];x=np.array([r[xkey] for r in rows]);y=np.array([r['error'] for r in rows])
        ax.loglog(x,y,'o-',label='Measured error');ax.loglog(x,y[-1]*x/x[-1],'--',label='First order')
        ax.set(xlabel='Time step' if xkey=='dt' else 'Cell width',ylabel='Mass-weighted L1 error')
        ax.set_title(title.replace(' exact ','\nexact ').replace(' time ','\ntime ').replace(' space ','\nspace '),fontsize=9)
        ax.xaxis.set_major_locator(FixedLocator(x))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos:f'{v:g}'))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.tick_params(axis='x',labelrotation=35,labelsize=7)
        ax.tick_params(axis='y',which='both',labelsize=7)
        ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
    axes[0].legend(fontsize=6.5)
    fig.savefig(out/'verification_convergence.png',dpi=600);fig.savefig(out/'verification_convergence.pdf');plt.close(fig)
    rows=report['kernel_quadrature'];fig,ax=plt.subplots(figsize=(5,3.5),constrained_layout=True)
    ax.loglog([r['modes'] for r in rows],[r['kernel_error'] for r in rows],'o-')
    ax.xaxis.set_major_locator(FixedLocator([r['modes'] for r in rows]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos:f'{v:g}'))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set(xlabel='Number of rate populations',ylabel='Sampled maximum absolute kernel error',title='Half-order kernel verification')
    fig.savefig(out/'kernel_verification.png',dpi=600);fig.savefig(out/'kernel_verification.pdf');plt.close(fig)
    names=[name for name in ['loading','pulse','repeated'] if (root/name/'history.csv').exists()]
    if names:
        fig,axes=plt.subplots(1,2,figsize=(9,3.5),constrained_layout=True)
        for name in names:
            a=np.genfromtxt(root/name/'history.csv',delimiter=',',names=True)
            axes[0].plot(a['time'],a['outlet_concentration'],label=name.capitalize())
            axes[1].plot(a['time'],a['inventory'],label=name.capitalize())
        axes[0].set(xlabel='Dimensionless time',ylabel='Outlet concentration')
        axes[1].set(xlabel='Dimensionless time',ylabel='Total column inventory')
        for ax in axes:ax.legend()
        fig.savefig(out/'illustrative_protocols.png',dpi=600);fig.savefig(out/'illustrative_protocols.pdf');plt.close(fig)
    print('Figures written to',out.resolve())

if __name__=='__main__':main()

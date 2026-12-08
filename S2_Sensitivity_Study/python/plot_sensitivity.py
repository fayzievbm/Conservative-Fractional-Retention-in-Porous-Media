"""Create the six Section 5 figures from saved, audited data (600 dpi PNG + PDF)."""
from pathlib import Path
import argparse,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze_sensitivity import Study,continuous_kernel
from retention_model import equilibrium,rate_spectrum,kernel

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--results',default='results/sensitivity');ap.add_argument('--output',default='figures');a=ap.parse_args()
    s=Study(a.results);out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    report=json.loads((s.root/'analysis.json').read_text())
    assert report['audit']['screening_pass_1pp']==207
    plt.rcParams.update({'font.family':'serif','font.size':8,'axes.titlesize':9,'axes.labelsize':8,
                         'legend.fontsize':7,'xtick.labelsize':7,'ytick.labelsize':7,'axes.grid':True,'grid.alpha':.18})
    sources={}
    def save(fig,name,ids):
        fig.savefig(out/(name+'.png'),dpi=600)
        fig.savefig(out/(name+'.pdf'));plt.close(fig);sources[name]=sorted(set(ids))
    def hist(m):return s.history(m)
    # Figure 2: the same refined baseline is used for all three protocols.
    fig,ax=plt.subplots(2,2,figsize=(6.45,4.5),constrained_layout=True);ids=[]
    cases={k:s.get(protocol=k,cells=800,dt=.0025) for k in ['loading','pulse','repeated']}
    for k in ['pulse','repeated']:cases[k]=s.get(protocol=k,cells=1600,dt=.00125)
    for k,m in cases.items():
        ids.append(m['case_id']);h=hist(m);obs=s.obs(m)
        if k=='loading':
            ax[0,0].plot(h['time'],h['outlet_concentration'],label='Outlet concentration')
            ax[0,0].plot(obs['time'],obs['retained_inventory'],label='Retained inventory')
            ax[0,0].axhline(.5,color='gray',ls=':',label='Equilibrium inventory')
        else:
            ax[0,1].plot(h['time'],h['outlet_concentration'],label=k.capitalize())
            end=m['configuration']['injection'][-1][1];mask=h['time']>=end
            ax[1,0].semilogy(h['time'][mask]-end,h['inventory'][mask],label=k.capitalize())
    state=np.load(s.root/'cases'/cases['pulse']['case_id']/'states.npz')
    for j in [1,2,4,6]:
        ax[1,1].plot(state['x'],state['snapshot_q'][j].sum(axis=1),label=f"Time {state['snapshot_times'][j]:g}")
    ax[0,0].set(title='(a) Continuous loading',xlabel='Dimensionless time',ylabel='Concentration or inventory',xlim=(0,10))
    ax[0,1].set(title='(b) Equal-dose pulse protocols',xlabel='Dimensionless time',ylabel='Outlet concentration',xlim=(0,10))
    ax[1,0].set(title='(c) Flushing after the last injection',xlabel='Time since injection ended',ylabel='Fraction of dose in column',xlim=(0,20))
    ax[1,1].set(title='(d) Single-pulse retained profiles',xlabel='Position along column',ylabel='Total retained concentration')
    for aa in ax.flat:aa.legend()
    save(fig,'Figure_2_Baseline_and_protocols',ids)
    # Figure 3: order controls plus a noncentral matched equilibrium experiment.
    fig,ax=plt.subplots(2,2,figsize=(6.45,4.5),constrained_layout=True);ids=[]
    betas=[.4,.6,.7,.8,1.];colors=plt.cm.viridis(np.linspace(.08,.9,len(betas)))
    conc=np.geomspace(.01,3,200)
    for beta,color in zip(betas,colors):
        m=s.get(beta=beta,cells=800,dt=.0025);ids.append(m['case_id']);h=hist(m)
        ax[0,0].plot(h['time'],h['outlet_concentration'],color=color,label=f'Order {beta:g}')
        mask=h['time']>=5
        ax[0,1].semilogy(h['time'][mask]-1,np.maximum(h['inventory'][mask],1e-15),color=color)
        ax[1,0].semilogx(conc,equilibrium(conc,1,1,beta,1),color=color)
    for mode in ['fixed','matched']:
        vals=[]
        for beta in betas:
            k=.25 if mode=='fixed' else .25**(1/beta)
            m=s.get(beta=beta,attachment=k);ids.append(m['case_id']);vals.append(100*m['remaining_age20'])
        ax[1,1].plot(betas,vals,'o-',label='Fixed attachment' if mode=='fixed' else 'Matched occupancy')
    ax[0,0].set(title='(a) Single-pulse breakthrough',xlabel='Dimensionless time',ylabel='Outlet concentration',xlim=(0,6));ax[0,0].legend()
    ax[0,1].set(title='(b) Late inventory',xlabel='Time since injection ended',ylabel='Fraction of injected dose',xlim=(4,29),ylim=(1e-10,1))
    ax[1,0].set(title='(c) Baseline equilibrium curves',xlabel='Imposed concentration',ylabel='Equilibrium occupied fraction');ax[1,0].axvline(1,color='gray',ls=':')
    ax[1,1].set(title='(d) Noncentral equilibrium control',xlabel='Fractional order',ylabel='Dose remaining after 20 flush units (%)');ax[1,1].legend()
    save(fig,'Figure_3_Order_and_equilibrium_controls',ids)
    # Figures 4-5: all map entries use the refined, complete factorial blocks.
    for figure,kind in [(4,'capacity'),(5,'release')]:
        fig,axes=plt.subplots(1,4,figsize=(6.45,2.35),constrained_layout=True);ids=[]
        vmax=100 if kind=='capacity' else 10*np.ceil(max(100*s.get(cells=200,dt=.01,beta=b,release_time=r,dispersion=1/pe)['remaining_age20'] for b in [.4,.6,.8,1.] for r in [.1,1.,10.] for pe in [10.,100.,1000.])/10)
        for ax,beta in zip(axes,[.4,.6,.8,1.]):
            z=np.zeros((3,3))
            for iy,y in enumerate([.1,1.,10.]):
                for ix,x in enumerate([.1,1.,10.] if kind=='capacity' else [10.,100.,1000.]):
                    p=dict(beta=beta,**(dict(capacity=x,attachment=y) if kind=='capacity' else dict(dispersion=1/x,release_time=y)))
                    m=s.get(cells=200,dt=.01,**p);z[iy,ix]=100*m['remaining_age20'];ids.append(m['case_id'])
            im=ax.imshow(z,origin='lower',vmin=0,vmax=vmax,cmap='YlGnBu',aspect='equal')
            ax.set_xticks(range(3),['0.1','1','10'] if kind=='capacity' else ['10','100','1000']);ax.set_yticks(range(3),['0.1','1','10'])
            ax.set(title=f'Order {beta:g}',xlabel='Capacity ratio' if kind=='capacity' else 'Péclet number');ax.grid(False)
            for iy,ix in np.ndindex(z.shape):
                txt='<0.01' if z[iy,ix]<.005 else f'{z[iy,ix]:.2f}'
                ax.text(ix,iy,txt,ha='center',va='center',fontsize=6.3,color='white' if z[iy,ix]>.55*vmax else 'black')
        axes[0].set_ylabel('Attachment number' if kind=='capacity' else 'Release-time ratio')
        fig.colorbar(im,ax=axes,shrink=.75,label='Dose remaining (%)')
        save(fig,'Figure_4_Capacity_attachment' if kind=='capacity' else 'Figure_5_Dispersion_release',ids)
    # Figure 6: changing velocity co-varies dimensionless kinetic parameters.
    fig,axes=plt.subplots(1,2,figsize=(6.45,2.9),constrained_layout=True);ids=[]
    for ax,mode in zip(axes,['fixed_D','fixed_Pe']):
        for factor in [.5,1.,2.]:
            m=s.get(attachment=1/factor,release_time=factor,dispersion=1/(100*factor) if mode=='fixed_D' else .01)
            ids.append(m['case_id']);h=hist(m)
            ax.plot(h['time'],h['outlet_concentration'],label=f'Velocity factor {factor:g}')
        ax.set(title='Fixed dispersion coefficient' if mode=='fixed_D' else 'Fixed Péclet number',xlabel='Advective time units',ylabel='Outlet concentration',xlim=(0,7));ax.legend()
    save(fig,'Figure_6_Velocity_controls',ids)
    # Figure 7: long-time observations and an independent kernel check.
    fig,axes=plt.subplots(1,2,figsize=(6.45,2.9),constrained_layout=True);ids=[]
    for beta in [.4,.7,1.]:
        m=s.get(beta=beta,release_time=10.,cells=400,dt=.005,modes=64,final_time=101.);ids.append(m['case_id']);h=hist(m);mask=h['time']>1
        axes[0].loglog(h['time'][mask]-1,h['inventory'][mask],label=f'Order {beta:g}')
    times=np.geomspace(1e-4,101,100)
    for beta,color in [(.4,'tab:blue'),(.7,'tab:orange')]:
        ref=np.array([continuous_kernel(t,beta,10.)[0] for t in times])
        for modes,ls in [(64,'--'),(256,'-')]:
            r,w=rate_spectrum(beta,10.,modes);err=abs(kernel(times,r,w)-ref)/ref
            axes[1].loglog(times,np.maximum(err,1e-14),color=color,ls=ls,label=f'Order {beta:g}, {modes} modes')
    axes[0].set(title='(a) Slow-release extension',xlabel='Time since injection ended',ylabel='Fraction of dose in column');axes[0].legend()
    axes[1].set(title='(b) Sampled kernel error',xlabel='Dimensionless lag',ylabel='Relative error');axes[1].legend(fontsize=6)
    save(fig,'Figure_7_Long_time_and_kernel',ids)
    (out/'figure_sources.json').write_text(json.dumps(sources,indent=2))
    print('Saved six figures at 600 dpi and as vector PDFs.')

if __name__=='__main__':main()

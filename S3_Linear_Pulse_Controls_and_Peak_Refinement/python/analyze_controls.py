"""Audit all new controls and make Figure 8 from saved outputs only."""
from pathlib import Path
import argparse, json, hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image

def analyze(root,figures):
    root=Path(root);figures=Path(figures);figures.mkdir(parents=True,exist_ok=True)
    entries=json.loads((root/'case_index.json').read_text())
    def select(group,model,n,beta=.7,protocol='single'):
        found=[m for m in entries if m['configuration']['group']==group and
               m['configuration']['model']==model and m['configuration']['parameters']['cells']==n and
               m['configuration']['parameters']['beta']==beta and m['configuration']['protocol']==protocol]
        assert len(found)==1,(group,model,n,beta,protocol)
        return found[0]
    def history(m):
        return np.loadtxt(root/'cases'/m['case_id']/'history.csv',delimiter=',',skiprows=1)
    pulse=[];curves={}
    for n in [384,768,1536]:
        for model in ['finite','linear']:
            ms={p:select('pulse_control',model,n,protocol=p) for p in ['single','short','repeated']}
            hs={p:history(m) for p,m in ms.items()}
            t=hs['short'][:,0]
            assert np.max(np.abs(t-hs['repeated'][:,0]))<1e-12
            dt=2/n
            composite=np.zeros((len(t),2))
            for start in [0,2,4]:
                shift=int(round(start/dt))
                composite[shift:]+=hs['short'][:len(t)-shift,1:3]
            defect=hs['repeated'][:,1:3]-composite
            row=dict(cells=n,dt=dt,model=model,single_remaining_percent=100*ms['single']['remaining_age20'],
                repeated_remaining_percent=100*ms['repeated']['remaining_age20'],
                superposed_remaining_percent=100*composite[-1,1],
                scheduling_difference_pp=100*(ms['repeated']['remaining_age20']-ms['single']['remaining_age20']),
                interaction_inventory_pp=100*defect[-1,1],max_outlet_nonadditivity=float(np.max(np.abs(defect[:,0]))),
                max_inventory_nonadditivity=float(np.max(np.abs(defect[:,1]))),
                case_ids={p:m['case_id'] for p,m in ms.items()})
            if model=='linear':
                assert max(row['max_outlet_nonadditivity'],row['max_inventory_nonadditivity'])<2e-10,row
            pulse.append(row)
            np.savetxt(root/f'superposition_{model}_{n}.csv',np.column_stack([t,hs['repeated'][:,1:3],composite,defect]),
                delimiter=',',header='time,repeated_outlet,repeated_inventory,superposed_outlet,superposed_inventory,outlet_difference,inventory_difference',comments='')
            if n==1536:curves[model]=(hs,composite,defect)
    pairwise=[];peaks=[]
    for n in [400,800,1600]:
        ps=[]
        for beta in [.4,.6,.7,.8,1.]:
            m=select('pairwise_peak','finite',n,beta=beta)
            h=history(m);p=float(h[:,1].max())
            assert p==m['peak']
            assert h[np.argmax(h[:,1]),0]<7.5
            ps.append((beta,p))
            peaks.append(dict(cells=n,beta=beta,peak=p,case_id=m['case_id']))
        for (b1,p1),(b2,p2) in zip(ps[:-1],ps[1:]):
            pairwise.append(dict(cells=n,beta_low=b1,beta_high=b2,peak_difference=p1-p2))
    assert all(r['peak_difference']>0 for r in pairwise)
    max_budget=max(m['diagnostics']['max_mass_defect'] for m in entries)
    max_identity=max(m['budget_residual_identity_error'] for m in entries)
    result=dict(new_cases=len(entries),pulse_comparison=pulse,pairwise_peaks=pairwise,individual_peaks=peaks,
                max_mass_budget_defect=max_budget,max_budget_residual_identity_error=max_identity,
                linear_superposition_passed=True,
                verified_original_source_hashes={n:hashlib.sha256((Path(__file__).parent/n).read_bytes()).hexdigest()
                    for n in ['solver.py','retention_model.py']})
    (root/'analysis.json').write_text(json.dumps(result,indent=2))
    for key,rows in [('pulse_comparison',pulse),('pairwise_peaks',pairwise),('individual_peaks',peaks)]:
        import csv
        fields=[k for k in rows[0] if k!='case_ids']
        with (root/f'{key}.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(rows)
    plt.rcParams.update({'font.family':'DejaVu Serif','font.size':10,'axes.titlesize':11,'legend.fontsize':8})
    fig,axes=plt.subplots(2,2,figsize=(10.2,7.4))
    t=curves['finite'][0]['repeated'][:,0]
    for model,color,label in [('finite','tab:blue','Finite capacity'),('linear','tab:orange','Unsaturated linear')]:
        hs,composite,defect=curves[model]
        axes[0,0].plot(t,hs['repeated'][:,1],color=color,label=label)
        for protocol,ls in [('single','-'),('repeated','--')]:
            h=hs[protocol];end=1 if protocol=='single' else 13/3
            ages=np.linspace(0,20,401)
            axes[0,1].semilogy(ages,np.interp(ages+end,h[:,0],h[:,2]),ls,color=color,
                label=f'{label}, {protocol}')
        axes[1,0].plot(t,defect[:,0],color=color,label=label)
    axes[0,0].plot(t,curves['finite'][1][:,0],'k--',lw=1.2,label='Sum of isolated finite-capacity pulses')
    axes[0,0].set(xlim=(0,8),xlabel='Dimensionless time',ylabel='Outlet concentration',title='(a) Repeated injection')
    axes[0,1].set(xlabel='Time since final injection ended',ylabel='Fraction of dose in column',title='(b) Recovery at common flushing age')
    axes[1,0].set(xlim=(0,10),xlabel='Dimensionless time',ylabel='Repeated minus superposed outlet',title='(c) Departure from pulse superposition')
    ns=np.array([384,768,1536])
    for model,color,label in [('finite','tab:blue','Finite capacity'),('linear','tab:orange','Unsaturated linear')]:
        rows=[r for r in pulse if r['model']==model]
        axes[1,1].plot(ns,[r['interaction_inventory_pp'] for r in rows],'o-',color=color,label=label)
    axes[1,1].set(xlabel='Spatial cells',ylabel='Inventory interaction (percentage points)',
                  title='(d) Interaction after 20 flushing units')
    axes[1,1].set_xticks(ns)
    for a in axes.flat:
        a.grid(alpha=.22);a.legend(frameon=True)
    fig.tight_layout()
    fig.savefig(figures/'Figure_8_Linear_Pulse_Comparison.png',dpi=600)
    fig.savefig(figures/'Figure_8_Linear_Pulse_Comparison.pdf')
    plt.close(fig)
    assert min(Image.open(figures/'Figure_8_Linear_Pulse_Comparison.png').info['dpi'])>599.9
    (figures/'figure_sources.json').write_text(json.dumps({'Figure_8':{
        'source':'results/analysis.json and individual history.csv files',
        'case_ids':[r['case_ids'] for r in pulse],'curves_cells':1536,'curves_dt':2/1536,
        'panels_ab_c':'finest-grid saved histories','panel_d':'three-grid superposition audit'}},indent=2))
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--results',type=Path,default=Path(__file__).parent/'results')
    parser.add_argument('--figures',type=Path,default=Path(__file__).parent/'figures')
    args=parser.parse_args();analyze(args.results,args.figures)

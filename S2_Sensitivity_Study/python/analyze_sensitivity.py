"""Audit saved simulations, compare independent refinements, and export tables."""
from pathlib import Path
import argparse,csv,json
import numpy as np
from scipy.integrate import quad
from scipy.special import erfcx
from retention_model import rate_spectrum,kernel

class Study:
    def __init__(self,root):
        self.root=Path(root)
        self.cases={p.parent.name:json.loads(p.read_text()) for p in (self.root/'cases').glob('*/metrics.json')}
    def get(self,protocol='pulse',cells=400,dt=.005,modes=64,final_time=30.,**params):
        p=dict(beta=.7,capacity=1.,attachment=1.,release_time=1.,dispersion=.01,**{})
        p.update(params)
        found=[]
        for m in self.cases.values():
            cfg=m['configuration'];par=cfg['parameters']
            if cfg['protocol']!=protocol or cfg['dt']!=dt or cfg['final_time']!=final_time:continue
            if par['cells']!=cells or par['modes']!=modes:continue
            if all(par[k]==v for k,v in p.items()):found.append(m)
        if len(found)!=1:raise KeyError((protocol,cells,dt,modes,p,len(found)))
        return found[0]
    def history(self,m):
        return np.genfromtxt(self.root/'cases'/m['case_id']/'history.csv',delimiter=',',names=True)
    def obs(self,m):
        return np.genfromtxt(self.root/'cases'/m['case_id']/'observables.csv',delimiter=',',names=True)

def compare(study,a,b):
    ha,hb=study.history(a),study.history(b)
    t=hb['time'];ac=np.interp(t,ha['time'],ha['outlet_concentration'])
    bc=hb['outlet_concentration']
    out=dict(peak_abs=abs(a['peak_concentration']-b['peak_concentration']),
             curve_l1_per_dose=float(np.trapezoid(abs(ac-bc),t)/b['injected']),
             outlet_linf=float(np.max(abs(ac-bc))),
             final_occupancy_abs=abs(a['final_mean_occupancy']-b['final_mean_occupancy']))
    if 'remaining_age20' in a:
        out['remaining_age20_abs']=abs(a['remaining_age20']-b['remaining_age20'])
    if a['t50'] is not None and b['t50'] is not None:out['t50_abs']=abs(a['t50']-b['t50'])
    return out

def continuous_kernel(t,beta,tau):
    """Independent adaptive integral of the analytic spectral density in log rate."""
    if beta==1:return np.exp(-t/tau),0.
    z=45/beta; b=np.pi*beta
    def fun(y):
        power=(t/tau)*np.exp(y)
        return 0. if power>745 else np.exp(-power)*np.sin(b)/(2*np.pi*(np.cosh(beta*y)+np.cos(b)))
    total=err=0.
    points=sorted(set([-z,-20.,-5.,0.,5.,20.,z]))
    for low,high in zip(points[:-1],points[1:]):
        val,e=quad(fun,low,high,epsabs=2e-12,epsrel=2e-11,limit=250)
        total+=val;err+=e
    return total,err

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--results',default='results/sensitivity');args=ap.parse_args()
    s=Study(args.results);root=s.root
    manifests={name:json.loads((root/(name+'.json')).read_text()) for name in ['exploratory','controls','refinement','long_time','screen_refined','publication']}
    assert len(manifests['exploratory']['entries'])==207
    all_cases=list(s.cases.values())
    for m in all_cases:
        if 'remaining_age20' in m:
            assert abs(m['remaining_age20']+m['recovery_age20']-1)<1e-8
    audit=dict(unique_simulations=len(all_cases),exploratory_runs=207,
               maximum_mass_defect=max(m['diagnostics']['max_mass_defect'] for m in all_cases),
               maximum_relative_budget=max(m['diagnostics']['max_mass_defect']/max(1,m['injected']) for m in all_cases),
               maximum_budget_identity_error=max(m['budget_identity_error'] for m in all_cases),
               minimum_mobile=min(m['diagnostics']['min_c'] for m in all_cases),
               minimum_retained=min(m['diagnostics']['min_q'] for m in all_cases),
               maximum_site_occupancy=max(m['diagnostics']['max_occupancy'] for m in all_cases),
               maximum_newton_iterations=max(m['diagnostics']['max_iterations'] for m in all_cases))
    ref=[]
    entries=manifests['refinement']['entries']
    for name in sorted({i['label'] for i in entries if i['group']=='joint_refinement'}):
        rows=[s.cases[i['case_id']] for i in entries if i['group']=='joint_refinement' and i['label']==name]
        rows.sort(key=lambda m:m['configuration']['parameters']['cells'])
        fine=rows[-1];mid=rows[-2]
        record=dict(name=name,protocol=fine['configuration']['protocol'],fine_case=fine['case_id'],
                    pairs=[dict(cells_a=a['configuration']['parameters']['cells'],
                                cells_b=b['configuration']['parameters']['cells'],**compare(s,a,b))
                           for a,b in zip(rows[:-1],rows[1:])])
        for group in ['time_refinement','space_refinement','rate_refinement']:
            other=s.cases[next(i['case_id'] for i in entries if i['group']==group and i['label']==name)]
            record[group]=compare(s,mid,other)
        ref.append(record)
    screening=[]
    for coarse_ent,fine_ent in zip(manifests['exploratory']['entries'],manifests['screen_refined']['entries']):
        a=s.cases[coarse_ent['case_id']];b=s.cases[fine_ent['case_id']]
        cmp=compare(s,a,b)
        key='final_occupancy_abs' if b['configuration']['protocol']=='loading' else 'remaining_age20_abs'
        screening.append(dict(coarse=a['case_id'],fine=b['case_id'],protocol=b['configuration']['protocol'],
                              principal_absolute_change=cmp[key],**cmp))
    audit['screening_pairs']=len(screening)
    audit['screening_max_principal_change']=max(r['principal_absolute_change'] for r in screening)
    audit['screening_pass_1pp']=sum(r['principal_absolute_change']<.01 for r in screening)
    # Peak and pointwise curve errors are intentionally not hidden by the inventory gate.
    audit['screening_max_peak_change']=max(r['peak_abs'] for r in screening)
    audit['screening_max_outlet_linf']=max(r['outlet_linf'] for r in screening)
    publication_checks=[]
    for ent in manifests['publication']['entries']:
        b=s.cases[ent['case_id']];cfg=b['configuration'];p=dict(cfg['parameters'])
        n=p.pop('cells');p.pop('modes')
        try:a=s.get(protocol=cfg['protocol'],cells=n//2,dt=2*cfg['dt'],**p)
        except KeyError:continue
        publication_checks.append(dict(group=ent['group'],label=ent['label'],protocol=cfg['protocol'],
                                        cells_a=n//2,cells_b=n,**compare(s,a,b)))
    order=[]
    for beta in [.4,.6,.7,.8,1.]:
        a=s.get(beta=beta,cells=800,dt=.0025);b=s.get(beta=beta,protocol='loading',cells=800,dt=.0025);c=s.get(beta=beta,protocol='repeated',cells=800,dt=.0025)
        order.append(dict(beta=beta,pulse_peak=a['peak_concentration'],pulse_remaining_age20=a['remaining_age20'],
                          pulse_retained_age20=a['retained_age20'],loading_t50=b['t50'],loading_t90=b['t90'],
                          loading_final_occupancy=b['final_mean_occupancy'],repeated_peak=c['peak_concentration'],
                          repeated_remaining_age20=c['remaining_age20']))
    controls=[]
    for ent in manifests['controls']['entries']:
        m=s.cases[ent['case_id']]
        controls.append(dict(group=ent['group'],label=ent['label'],case_id=m['case_id'],
                             peak=m['peak_concentration'],remaining_age20=m['remaining_age20'],
                             recovery_age20=m['recovery_age20']))
    long=[]
    for beta in [.4,.7,1.]:
        a=s.get(beta=beta,release_time=10.,cells=200,dt=.01,final_time=101.,modes=64)
        b=s.get(beta=beta,release_time=10.,cells=200,dt=.01,final_time=101.,modes=256)
        c=s.get(beta=beta,release_time=10.,cells=400,dt=.005,final_time=101.,modes=64)
        long.append(dict(beta=beta,remaining_age100=c['final_inventory'],retained_age100=c['final_retained'],
                         mode_comparison=compare(s,a,b),mode_final_inventory_abs=abs(a['final_inventory']-b['final_inventory']),
                         grid_final_inventory_abs=abs(a['final_inventory']-c['final_inventory'])))
    kernel_checks=[];times=np.geomspace(1e-5,101.,100)
    for beta,tau in [(b,r) for b in [.4,.6,.7,.8] for r in [.1,1.,10.]]+[(.5,1.)]:
        reference=np.array([continuous_kernel(t,beta,tau)[0] for t in times])
        if beta==.5:
            independent_error=float(np.max(abs(reference-erfcx(np.sqrt(times/tau)))))
            assert independent_error<1e-10
            audit['adaptive_integral_half_order_error']=independent_error
        row=dict(beta=beta,release_time=tau)
        for modes in [64,256]:
            r,w=rate_spectrum(beta,tau,modes);approx=kernel(times,r,w)
            row[f'max_absolute_{modes}']=float(np.max(abs(approx-reference)))
            late=times>=1
            row[f'late_max_relative_{modes}']=float(np.max(abs(approx[late]-reference[late])/reference[late]))
        kernel_checks.append(row)
    stress=[]
    for beta in [.4,.7,1.]:
        m=s.get(protocol='loading',beta=beta,attachment=1000.,cells=400,dt=.005,modes=256,final_time=10.)
        expected=1000.**beta/(1+1000.**beta)
        stress.append(dict(beta=beta,mean_occupancy=m['final_mean_occupancy'],equilibrium=expected,
                           max_site_occupancy=m['diagnostics']['max_occupancy'],max_mass_defect=m['diagnostics']['max_mass_defect']))
    interaction=[]
    for beta in [.4,.6,.8,1.]:
        def val(B,K):return s.get(beta=beta,capacity=B,attachment=K,cells=200,dt=.01)['remaining_age20']
        interaction.append(dict(beta=beta,endpoint_mixed_difference=val(10.,10.)-val(.1,10.)-val(10.,.1)+val(.1,.1)))
    report=dict(audit=audit,refinement=ref,screening=screening,publication_checks=publication_checks,order_comparison=order,controls=controls,long_time=long,kernel_checks=kernel_checks,stress=stress,interaction=interaction,
                kernel_window=[float(times[0]),float(times[-1])],kernel_sample_count=len(times))
    (root/'analysis.json').write_text(json.dumps(report,indent=2))
    fields=['case_id','protocol','cells','dt','modes','beta','capacity','attachment','release_time','Pe','final_time',
            'peak_concentration','peak_time','t50','t90','final_inventory','final_retained','final_mean_occupancy',
            'remaining_age20','retained_age20','recovery_age20','max_mass_defect','max_occupancy']
    with (root/'all_case_metrics.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader()
        for m in sorted(all_cases,key=lambda a:a['case_id']):
            cfg=m['configuration'];p=cfg['parameters']
            row={k:m.get(k,'') for k in fields}
            row.update({k:cfg[k] for k in ['protocol','dt','final_time']})
            row.update({k:p[k] for k in ['cells','modes','beta','capacity','attachment','release_time']})
            row.update(Pe=1/p['dispersion'],max_mass_defect=m['diagnostics']['max_mass_defect'],max_occupancy=m['diagnostics']['max_occupancy'])
            writer.writerow(row)
    print(json.dumps({k:report[k] for k in ['audit','order_comparison','controls','long_time','stress']},indent=2))

if __name__=='__main__':main()

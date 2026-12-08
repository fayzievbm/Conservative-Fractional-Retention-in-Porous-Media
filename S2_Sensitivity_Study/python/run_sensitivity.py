"""Reproduce the Section 5 study using the unchanged, verified Section 4 solver.

Each unique simulation is cached with its complete input and core-source hashes.
The default exploratory design is the 207-run design in the article plan.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
import csv
import hashlib
import itertools
import json
from pathlib import Path
import time
import numpy as np
from retention_model import Parameters, PulseSchedule
from solver import Solver, save_result

HERE=Path(__file__).resolve().parent
BASE=dict(beta=.7,capacity=1.,attachment=1.,release_time=1.,dispersion=.01)
ORDERS=[.4,.6,.8,1.]

class RecordedSolver(Solver):
    """Record physical inventories after the original solver's update."""
    def __init__(self,p):
        super().__init__(p)
        self.inventories=[[0.,0.,0.]]
    def step(self,*args,**kwargs):
        c,q,info=super().step(*args,**kwargs)
        self.inventories.append([self.h*self.p.porosity*c.sum(),
                                 self.h*q.sum(),float(np.max(q.sum(axis=1)/self.p.capacity))])
        return c,q,info

def crossing(t,y,level):
    hits=np.flatnonzero(y>=level)
    if not len(hits):return None
    i=int(hits[0])
    if i==0:return float(t[0])
    return float(t[i-1]+(level-y[i-1])*(t[i]-t[i-1])/(y[i]-y[i-1]))

def configuration(params=None,protocol='pulse',cells=100,dt=.02,modes=64,final_time=30.):
    p={**BASE,**(params or {}),'cells':cells,'modes':modes}
    intervals={'pulse':[[0.,1.,1.]],'repeated':[[0.,1/3,1.],[2.,2+1/3,1.],[4.,4+1/3,1.]],
               'loading':[[0.,final_time,1.]]}[protocol]
    return dict(parameters=p,protocol=protocol,injection=intervals,dt=dt,final_time=final_time)

def case_id(cfg):
    return hashlib.sha256(json.dumps(cfg,sort_keys=True).encode()).hexdigest()[:16]

def run_one(job):
    cfg,root=job;root=Path(root);cid=case_id(cfg);folder=root/'cases'/cid
    source_hash={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest()
                 for name in ['solver.py','retention_model.py']}
    cached=folder/'metrics.json'
    if cached.exists():
        m=json.loads(cached.read_text())
        if m['source_hashes']==source_hash and m['configuration']==cfg:return m
        raise RuntimeError('Cached case does not match current source; use a new output directory.')
    solver=RecordedSolver(Parameters(**cfg['parameters']))
    schedule=PulseSchedule(cfg['injection'])
    out=solver.simulate(schedule,cfg['final_time'],cfg['dt'],save_every=0,snapshot_count=7)
    hist=out['history'];t=hist[:,0];inv=np.asarray(solver.inventories)
    assert inv.shape==(len(t),3)
    assert np.max(np.abs(inv[:,0]+inv[:,1]-hist[:,2]))<2e-12
    diag=out['diagnostics'];dose=float(hist[-1,3])
    expected=solver.p.velocity*schedule.integral(0,cfg['final_time'])
    assert abs(dose-expected)<2e-11*max(1.,expected)
    assert diag['min_c']>=-1e-12 and diag['min_q']>=-1e-12 and diag['max_occupancy']<=1+1e-12
    budget_difference=np.max(np.abs(hist[:,6]-hist[:,9]))
    assert budget_difference<2e-10*max(1.,dose),budget_difference
    assert diag['max_mass_defect']<1e-8*max(1.,dose)
    peak=int(np.argmax(hist[:,1]))
    m=dict(case_id=cid,configuration=cfg,source_hashes=source_hash,
           peak_concentration=float(hist[peak,1]),peak_time=float(t[peak]),
           t50=crossing(t,hist[:,1],.5),t90=crossing(t,hist[:,1],.9),
           final_outlet=float(hist[-1,1]),final_inventory=float(hist[-1,2]),
           final_retained=float(inv[-1,1]),final_mean_occupancy=float(inv[-1,1]/solver.p.capacity),
           recovery_final=float(hist[-1,4]/dose),injected=dose,
           budget_identity_error=float(budget_difference),diagnostics=diag)
    if cfg['protocol']!='loading':
        end=cfg['injection'][-1][1];target=end+20
        if target<=t[-1]:
            m.update(remaining_age20=float(np.interp(target,t,hist[:,2])/dose),
                     retained_age20=float(np.interp(target,t,inv[:,1])/dose),
                     recovery_age20=float(np.interp(target,t,hist[:,4])/dose),
                     outlet_age20=float(np.interp(target,t,hist[:,1])))
    save_result(out,folder)
    np.savetxt(folder/'observables.csv',np.column_stack([t,inv]),delimiter=',',
               header='time,mobile_inventory,retained_inventory,max_total_occupancy',comments='')
    (folder/'configuration.json').write_text(json.dumps(cfg,indent=2))
    cached.write_text(json.dumps(m,indent=2))
    return m

def add(items,group,label,params=None,protocol='pulse',**kw):
    items.append(dict(group=group,label=label,configuration=configuration(params,protocol,**kw)))

def design(stage):
    items=[]
    if stage=='screen_refined':
        items=design('exploratory')
        for i in items:
            i['group']='screen_refined'
            i['configuration']['parameters']['cells']=200
            i['configuration']['dt']=.01
        return items
    if stage=='publication':
        for beta in [*ORDERS,.7]:
            for protocol in ['loading','pulse','repeated']:
                add(items,'publication',f'beta{beta}',dict(beta=beta),protocol,cells=800,dt=.0025)
        for beta in [.4,.6,1.]:
            for mode in ['fixed','matched']:
                k=.25 if mode=='fixed' else .25**(1/beta)
                add(items,'control_check',f'{mode}_beta{beta}',dict(beta=beta,attachment=k),cells=800,dt=.0025)
        for factor in [.5,2.]:
            for mode in ['fixed_D','fixed_Pe']:
                p=dict(attachment=1/factor,release_time=factor,dispersion=1/(100*factor) if mode=='fixed_D' else .01)
                add(items,'velocity_check',f'{mode}_factor{factor}',p,cells=800,dt=.0025)
        add(items,'fine_curve_check','baseline',BASE,cells=1600,dt=.00125)
        add(items,'fine_curve_check','repeated',BASE,'repeated',cells=1600,dt=.00125)
        add(items,'fine_curve_check','high_Pe',dict(beta=.4,dispersion=.001),cells=1600,dt=.00125)
        return items
    if stage=='stress':
        for beta in [.4,.7,1.]:
            add(items,'capacity_stress',f'beta{beta}',dict(beta=beta,attachment=1000.),'loading',cells=100,dt=.02,final_time=10.)
            add(items,'capacity_stress',f'beta{beta}',dict(beta=beta,attachment=1000.),'loading',cells=400,dt=.005,modes=256,final_time=10.)
        return items
    if stage=='long_refined':
        for beta in [.4,.7,1.]:
            add(items,'long_refined',f'beta{beta}',dict(beta=beta,release_time=10.),cells=400,dt=.005,modes=64,final_time=101.)
        return items
    if stage=='exploratory':
        points={}
        for beta,B,K in itertools.product(ORDERS,[.1,1.,10.],[.1,1.,10.]):
            p={**BASE,'beta':beta,'capacity':B,'attachment':K}
            key=json.dumps(p,sort_keys=True)
            points.setdefault(key,dict(params=p,blocks=[]))['blocks'].append('capacity_attachment')
        for beta,Pe,R in itertools.product(ORDERS,[10.,100.,1000.],[.1,1.,10.]):
            p={**BASE,'beta':beta,'dispersion':1/Pe,'release_time':R}
            key=json.dumps(p,sort_keys=True)
            points.setdefault(key,dict(params=p,blocks=[]))['blocks'].append('dispersion_release')
        points[json.dumps(BASE,sort_keys=True)]=dict(params=BASE,blocks=['baseline'])
        assert len(points)==69
        for point in points.values():
            for protocol in ['loading','pulse','repeated']:
                add(items,'exploratory','+'.join(point['blocks']),point['params'],protocol)
        assert len(items)==207
    elif stage=='controls':
        # Both curves match at C=1 for beta=1; lower orders adjust K for s*=0.2.
        for beta in [*ORDERS,.7]:
            for mode in ['fixed','matched']:
                k=.25 if mode=='fixed' else .25**(1/beta)
                add(items,'equilibrium_control',f'{mode}_beta{beta}',dict(beta=beta,attachment=k),
                    cells=400,dt=.005)
        for factor in [.5,1.,2.]:
            for mode in ['fixed_D','fixed_Pe']:
                p=dict(attachment=1/factor,release_time=factor,
                       dispersion=1/(100*factor) if mode=='fixed_D' else .01)
                add(items,'velocity',f'{mode}_factor{factor}',p,cells=400,dt=.005)
    elif stage=='refinement':
        targets=[('baseline',BASE,'pulse'),('classical',dict(beta=1.),'pulse'),
                 ('broad',dict(beta=.4),'pulse'),('high_Pe',dict(beta=.4,dispersion=.001),'pulse'),
                 ('high_capacity',dict(beta=.4,capacity=10.,attachment=10.),'pulse'),
                 ('slow_release',dict(beta=.4,release_time=10.),'pulse'),
                 ('repeated',BASE,'repeated'),('loading',dict(beta=.4,capacity=10.,attachment=10.),'loading')]
        for name,p,protocol in targets:
            for n,dt in [(100,.02),(200,.01),(400,.005),(800,.0025)]:
                add(items,'joint_refinement',name,p,protocol,cells=n,dt=dt)
            # Independent time, space, and rate perturbations at N=400.
            add(items,'time_refinement',name,p,protocol,cells=400,dt=.0025)
            add(items,'space_refinement',name,p,protocol,cells=800,dt=.005)
            add(items,'rate_refinement',name,p,protocol,cells=400,dt=.005,modes=256)
        for beta in [*ORDERS,.7]:
            for protocol in ['loading','pulse','repeated']:
                add(items,'order_curves',f'beta{beta}',dict(beta=beta),protocol,cells=400,dt=.005)
    elif stage=='long_time':
        for beta in [.4,.7,1.]:
            for modes in [64,256]:
                add(items,'long_time',f'beta{beta}',dict(beta=beta,release_time=10.),
                    cells=200,dt=.01,modes=modes,final_time=101.)
    else:raise ValueError(stage)
    return items

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--stage',choices=['exploratory','controls','refinement','long_time','screen_refined','publication','stress','long_refined'],required=True)
    ap.add_argument('--output',default='results/sensitivity')
    ap.add_argument('--workers',type=int,default=4)
    args=ap.parse_args();root=Path(args.output).resolve();root.mkdir(parents=True,exist_ok=True)
    items=design(args.stage)
    unique={case_id(i['configuration']):i['configuration'] for i in items}
    started=time.perf_counter();results={}
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futures={ex.submit(run_one,(cfg,str(root))):cid for cid,cfg in unique.items()}
        for count,f in enumerate(as_completed(futures),1):
            m=f.result();results[m['case_id']]=m
            if count%5==0 or count==len(unique):
                print(f'{args.stage}: {count}/{len(unique)} completed, {time.perf_counter()-started:.1f}s',flush=True)
    for item in items:item['case_id']=case_id(item.pop('configuration'))
    manifest=dict(stage=args.stage,entries=items,unique_cases=len(unique),elapsed_seconds=time.perf_counter()-started)
    (root/(args.stage+'.json')).write_text(json.dumps(manifest,indent=2))
    print('COMPLETE',args.stage,len(unique),'cases',flush=True)

if __name__=='__main__':main()

"""Independent linear-reference controls; original finite-capacity solver unchanged."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
from pathlib import Path
import hashlib, json, platform
import numpy as np
from scipy.integrate import solve_ivp, quad
import scipy
from retention_model import Parameters, PulseSchedule
from solver import Solver, tridiagonal_solve, save_result

HERE=Path(__file__).resolve().parent

class LinearSolver(Solver):
    """q'_j = k_a Q_j c - r_j q_j: no hard capacity restriction."""
    def step(self,c,q,dt,cin,total_source=None,site_source=None):
        if total_source is not None or site_source is not None:
            raise ValueError('These controls have no artificial source.')
        p=self.p
        denom=1+dt*self.r
        old=q/denom
        gain=dt*p.attachment*self.Q/denom
        rhs=p.porosity*c+q.sum(axis=1)+dt*self.boundary_source(cin)
        cn=tridiagonal_solve(dt*self.lower,
            p.porosity+gain.sum()+dt*self.diagonal,dt*self.upper,rhs-old.sum(axis=1))
        qn=old+cn[:,None]*gain
        residual=p.porosity*cn+qn.sum(axis=1)+dt*self.apply_transport(cn)-rhs
        if min(cn.min(),qn.min()) < -1e-12 or not np.all(np.isfinite(qn)):
            raise RuntimeError('Linear reference lost nonnegativity or finiteness.')
        return cn,qn,dict(iterations=1,residual_inf=float(np.abs(residual).max()),
            residual_signed_mass=float(self.h*residual.sum()),
            residual_absolute_mass=float(self.h*np.abs(residual).sum()))

def hashes():
    return {n:hashlib.sha256((HERE/n).read_bytes()).hexdigest()
            for n in ['solver.py','retention_model.py','pulse_controls.py']}

def job(config,root):
    serial=json.dumps(config,sort_keys=True)
    cid=hashlib.sha256(serial.encode()).hexdigest()[:16]
    folder=Path(root)/'cases'/cid
    if (folder/'metrics.json').exists():
        m=json.loads((folder/'metrics.json').read_text())
        if m['source_hashes']!=hashes():raise RuntimeError('Use a new output root after source changes.')
        return m
    p=Parameters(**config['parameters'])
    cls=LinearSolver if config['model']=='linear' else Solver
    solver=cls(p)
    out=solver.simulate(PulseSchedule(config['injection']),config['final_time'],
                        config['dt'],save_every=0,snapshot_count=5)
    h=out['history']; dose=float(h[-1,3])
    defect=out['diagnostics']['max_mass_defect']
    identity=float(np.max(np.abs(h[:,6]-h[:,9])))
    assert defect<2e-8 and identity<2e-10, (defect,identity)
    assert min(out['diagnostics']['min_c'],out['diagnostics']['min_q'])>=-1e-12
    if config['model']=='finite':
        assert out['diagnostics']['max_occupancy']<=1+1e-12
    end=config['injection'][-1][1]
    m=dict(case_id=cid,configuration=config,source_hashes=hashes(),
           peak=float(h[:,1].max()),dose=dose,diagnostics=out['diagnostics'],
           budget_residual_identity_error=identity)
    if end+20<=config['final_time']+1e-12:
        m['remaining_age20']=float(np.interp(end+20,h[:,0],h[:,2])/dose)
    save_result(out,folder)
    (folder/'configuration.json').write_text(json.dumps(config,indent=2))
    (folder/'metrics.json').write_text(json.dumps(m,indent=2))
    return m

def configurations():
    configs=[]
    schedules={'single':[[0,1,1]],'short':[[0,1/3,1]],
               'repeated':[[0,1/3,1],[2,7/3,1],[4,13/3,1]]}
    for n in [384,768,1536]:
        for model in ['finite','linear']:
            for protocol,injection in schedules.items():
                configs.append(dict(group='pulse_control',model=model,protocol=protocol,
                    parameters=dict(cells=n,beta=.7,capacity=1.,attachment=1.,
                        release_time=1.,dispersion=.01,modes=64),
                    dt=2/n,final_time=73/3,injection=injection))
    # Fresh runs at every mesh avoid relying on an incomplete cached pairwise comparison.
    for n in [400,800,1600]:
        for beta in [.4,.6,.7,.8,1.]:
            configs.append(dict(group='pairwise_peak',model='finite',protocol='single',
                parameters=dict(cells=n,beta=beta,capacity=1.,attachment=1.,
                    release_time=1.,dispersion=.01,modes=64),
                dt=2/n,final_time=8.,injection=schedules['single']))
    return configs

def verify(root):
    root=Path(root);root.mkdir(parents=True,exist_ok=True)
    p=Parameters(cells=6,modes=3)
    s=LinearSolver(p,rates=np.array([.1,1.,10.]),weights=np.array([.2,.5,.3]))
    n=p.cells;m=len(s.r)
    def rhs(t,y):
        c=y[:n];q=y[n:].reshape(n,m)
        f=p.attachment*c[:,None]*s.Q-s.r*q
        return np.r_[(-s.apply_transport(c)+s.boundary_source(1.)-f.sum(axis=1))/p.porosity,f.ravel()]
    zero=np.zeros(n+n*m);force=rhs(0,zero)
    jac=np.column_stack([rhs(0,e)-force for e in np.eye(len(zero))])
    ref=solve_ivp(rhs,[0,.4],zero,method='Radau',jac=jac,rtol=2e-12,atol=2e-14)
    assert ref.success
    errors=[]
    for dt in [.04,.02,.01,.005]:
        out=s.simulate(PulseSchedule([[0,.4,1]]),.4,dt,save_every=0)
        err=s.h*(p.porosity*np.abs(out['c_final']-ref.y[:n,-1]).sum()
            +np.abs(out['q_final']-ref.y[n:,-1].reshape(n,m)).sum())
        errors.append(float(err))
    orders=np.log2(np.array(errors[:-1])/errors[1:])
    assert errors[-1]<errors[0] and min(orders)>.85,orders
    # Half-order tail and quadrature checks independently verify the corollary's formula.
    tails=[]
    for beta in [.2,.4,.7,.9]:
        b=np.pi*beta
        for y in [2.,10.,100.]:
            exact=np.arctan2(np.sin(b),y+np.cos(b))/b
            integral=quad(lambda z:np.sin(b)/(b*(1+2*z*np.cos(b)+z*z)),
                          y,np.inf,epsabs=2e-13,epsrel=2e-12)[0]
            upper=2*np.sin(b)/(b*y)
            assert abs(exact-integral)<2e-12 and exact<=upper
            tails.append(dict(beta=beta,scaled_cutoff_power=y,tail=exact,integral=integral,upper=upper))
    data=dict(all_passed=True,linear_radau_errors=errors,observed_orders=orders.tolist(),
              tail_checks=tails,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__)
    (root/'verification.json').write_text(json.dumps(data,indent=2))
    print(json.dumps({'verification':True,'linear_Radau_orders':orders.tolist()}),flush=True)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,default=HERE/'results')
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--verify-only',action='store_true')
    args=parser.parse_args()
    verify(args.output)
    if args.verify_only:return
    configs=configurations()
    (args.output/'design.json').write_text(json.dumps(configs,indent=2))
    found=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures={pool.submit(job,c,args.output):c for c in configs}
        for f in as_completed(futures):
            m=f.result();found.append(m)
            c=m['configuration']
            print(json.dumps({'completed':len(found),'of':len(configs),'model':c['model'],
                'protocol':c['protocol'],'cells':c['parameters']['cells'],'beta':c['parameters']['beta'],
                'peak':m['peak'],'remaining_age20':m.get('remaining_age20')}),flush=True)
    (args.output/'case_index.json').write_text(json.dumps(sorted(found,key=lambda m:m['case_id']),indent=2))

if __name__=='__main__':main()

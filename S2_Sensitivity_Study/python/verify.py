"""Reproduce the verification suite and its tables. Requires NumPy and SciPy.

No experimental calibration is performed. Artificial forcing is used only in
the explicitly labeled manufactured-solution tests.
"""
import argparse,csv,json,math,platform,time
from dataclasses import replace
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import solve_ivp,quad
from scipy.special import erfcx
from retention_model import Parameters,PulseSchedule,rate_spectrum,rate_quantile,kernel,equilibrium,time_grid
from solver import Solver,save_result
import solver as solver_module
from benchmarks import closed_single_rate,exact_manufactured,ManufacturedInput,manufactured_source,state_l1

REPORT={}
OUT=Path('results/verification')

def orders(rows,key='error',scale='dt'):
    for i,row in enumerate(rows):
        row['order']=None if i==0 else math.log(rows[i-1][key]/row[key])/math.log(rows[i-1][scale]/row[scale])
    return rows

def save_table(name,rows):
    REPORT[name]=rows
    with (OUT/(name+'.csv')).open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def check_flux_and_validation():
    rng=np.random.default_rng(431)
    for boundary in ['open','closed']:
        p=Parameters(cells=13,boundary=boundary,velocity=1 if boundary=='open' else 0)
        s=Solver(p);c=rng.uniform(0,2,p.cells);cin=0.7
        lhs=s.apply_transport(c)-s.boundary_source(cin)
        rhs=np.diff(s.fluxes(c,cin))/s.h
        assert np.max(np.abs(lhs-rhs))<2e-13
    for bad in [dict(beta=0),dict(beta=1.1),dict(cells=1),dict(capacity=-1),dict(boundary='closed',velocity=1),dict(velocity=float('inf'))]:
        try:Parameters(**bad).validate()
        except ValueError:pass
        else:raise AssertionError('invalid parameters accepted')
    lower=-rng.uniform(.1,1,16);upper=-rng.uniform(.1,1,16)
    diagonal=np.full(17,3.0);rhs=rng.uniform(0,1,17)
    reference=solver_module.tridiagonal_solve(lower,diagonal,upper,rhs)
    scipy_backend=solver_module.solve_banded
    try:
        solver_module.solve_banded=None
        fallback=solver_module.tridiagonal_solve(lower,diagonal,upper,rhs)
    finally:
        solver_module.solve_banded=scipy_backend
    assert np.max(np.abs(fallback-reference))<2e-15
    tiny=time_grid(1e-13,2e-14)
    assert tiny[0]==0 and tiny[-1]==1e-13 and len(tiny)>=6
    pulses=PulseSchedule([[.1,.2,2],[.25,.26,3]])
    assert abs(pulses.integral(0,1)-.23)<1e-14
    return {'maximum_flux_identity_tolerance':2e-13,'invalid_parameter_cases':6,
            'fallback_solver_error':float(np.max(np.abs(fallback-reference)))}

def check_closed_exact():
    rows=[]
    for dt in [.05,.025,.0125,.00625]:
        p=Parameters(cells=12,boundary='closed',velocity=0,dispersion=.03,attachment=2,beta=1,release_time=2)
        s=Solver(p)
        result=s.simulate(PulseSchedule([]),1,dt,c0=np.ones(p.cells),save_every=0)
        ce,qe=closed_single_rate(1)
        error=state_l1(s,result['c_final'],result['q_final'],np.full(p.cells,ce),np.full((p.cells,1),qe))
        rows.append(dict(dt=dt,error=error,mass_defect=result['diagnostics']['max_mass_defect']))
    orders(rows);save_table('closed_exact_time',rows)
    assert .85<rows[-1]['order']<1.15
    assert max(x['mass_defect'] for x in rows)<1e-10
    return rows[-1]

def check_manufactured_time():
    rows=[];r=np.array([.1,1.,10.]);w=np.array([.2,.5,.3])
    for dt in [.04,.02,.01,.005]:
        s=Solver(Parameters(cells=40,dispersion=.025),r,w)
        c0,q0,_,_=exact_manufactured(0,s)
        result=s.simulate(ManufacturedInput(),.4,dt,c0,q0,
            source=lambda t,s:manufactured_source(t,s,True),save_every=0)
        ce,qe,_,_=exact_manufactured(.4,s)
        error=state_l1(s,result['c_final'],result['q_final'],ce,qe)
        rows.append(dict(dt=dt,error=error,mass_defect=result['diagnostics']['max_mass_defect']))
    orders(rows);save_table('manufactured_time',rows)
    assert .8<rows[-1]['order']<1.2
    return rows[-1]

def check_manufactured_space():
    rows=[];r=np.array([.1,1.,10.]);w=np.array([.2,.5,.3])
    for n in [25,50,100,200]:
        s=Solver(Parameters(cells=n,dispersion=.025),r,w)
        dt=.2*s.h**2
        c0,q0,_,_=exact_manufactured(0,s)
        result=s.simulate(ManufacturedInput(),.05,dt,c0,q0,
            source=lambda t,s:manufactured_source(t,s,False),save_every=0)
        ce,qe,_,_=exact_manufactured(.05,s)
        error=state_l1(s,result['c_final'],result['q_final'],ce,qe)
        rows.append(dict(cells=n,h=s.h,dt=dt,error=error,mass_defect=result['diagnostics']['max_mass_defect']))
        print('  spatial cells',n,'error',error,flush=True)
    orders(rows,scale='h');save_table('manufactured_space',rows)
    assert .8<rows[-1]['order']<1.2
    return rows[-1]

def check_independent_mol():
    s=Solver(Parameters(cells=8,dispersion=.02,attachment=1.5),np.array([.1,1,10]),np.array([.2,.5,.3]))
    n=s.p.cells;m=len(s.r)
    def rhs(t,y):
        c=y[:n];q=y[n:].reshape(n,m)
        f=s.p.attachment*c[:,None]*(s.Q-q)-s.r*q
        dc=(-s.apply_transport(c)+s.boundary_source(1)-f.sum(axis=1))/s.p.porosity
        return np.r_[dc,f.ravel()]
    ref=solve_ivp(rhs,[0,.4],np.zeros(n*(m+1)),method='Radau',rtol=2e-11,atol=2e-13)
    assert ref.success
    ce=ref.y[:n,-1];qe=ref.y[n:,-1].reshape(n,m)
    rows=[]
    for dt in [.02,.01,.005,.0025]:
        result=s.simulate(PulseSchedule([[0,.4,1]]),.4,dt,save_every=0)
        rows.append(dict(dt=dt,error=state_l1(s,result['c_final'],result['q_final'],ce,qe)))
    orders(rows);save_table('independent_mol',rows)
    assert .8<rows[-1]['order']<1.2
    return dict(reference='scipy solve_ivp Radau, independently integrated full MOL state',last=rows[-1])

def check_kernel_and_equilibrium():
    times=np.geomspace(1e-6,100,800);exact=erfcx(np.sqrt(times))
    rows=[]
    for m in [16,32,64,128,256,512]:
        r,w=rate_spectrum(.5,1,m)
        err=np.max(np.abs(kernel(times,r,w)-exact))
        a=np.geomspace(1e-3,1e3,151)
        eq=(a[:,None]/(a[:,None]+r))@w
        rows.append(dict(modes=m,kernel_error=float(err),equilibrium_error=float(np.max(np.abs(eq-np.sqrt(a)/(1+np.sqrt(a)))))))
    save_table('kernel_quadrature',rows)
    assert rows[-1]['kernel_error']<2e-7
    eqrows=[]
    for beta in [.4,.7,.9,1]:
        r,w=rate_spectrum(beta,1,256)
        a=np.geomspace(.01,100,81)
        errors=np.abs((a[:,None]/(a[:,None]+r))@w-equilibrium(a,1,1,beta,1))
        eqrows.append(dict(beta=beta,max_error=float(errors.max()),modes=len(r)))
    save_table('equilibrium_general_orders',eqrows)
    assert max(v['max_error'] for v in eqrows)<2e-6
    return {'half_order_kernel':rows[-1],'general_equilibrium':eqrows}

def check_loading_integral():
    rows=[]
    for beta in [.4,.7,.9]:
        a=1.3;t=2.0
        def integrand(u):
            r=float(rate_quantile(np.array([u]),beta)[0])
            return a/(a+r)*(-np.expm1(-(a+r)*t))
        reference,quad_error=quad(integrand,0,1,epsabs=1e-11,epsrel=1e-11,limit=300)
        for m in [32,64,128]:
            r,w=rate_spectrum(beta,1,m)
            approximation=np.sum(w*a/(a+r)*(-np.expm1(-(a+r)*t)))
            rows.append(dict(beta=beta,modes=m,error=float(abs(approximation-reference)),reference_quad_error=quad_error))
    save_table('prescribed_loading',rows)
    assert max(x['error'] for x in rows if x['modes']==128)<1e-6
    return {'maximum_error_at_128_modes':max(x['error'] for x in rows if x['modes']==128)}

def check_l1_contraction():
    s=Solver(Parameters(cells=24,modes=16,beta=.7,dispersion=.03))
    x=s.x
    c1=.4+.2*np.cos(2*np.pi*x);c2=.3+.1*np.sin(2*np.pi*x)
    q1=s.Q[None,:]*np.full((24,len(s.r)),.15)
    q2=s.Q[None,:]*np.full((24,len(s.r)),.35)
    schedule=PulseSchedule([[0,.5,1]])
    a=s.simulate(schedule,1,.02,c1,q1,save_every=1)
    b=s.simulate(schedule,1,.02,c2,q2,save_every=1)
    errors=[]
    for st1,st2 in zip(a['states'],b['states']):
        errors.append(state_l1(s,st1[1],st1[2],st2[1],st2[2]))
    violation=float(np.max(np.diff(errors)))
    assert violation<1e-10
    return dict(initial_l1=errors[0],final_l1=errors[-1],largest_step_increase=violation)

def check_physical_bounds():
    rows=[]
    for beta in [.4,.7,1.0]:
        for B,K,tau,dt in [(1,1,1,.05),(5,20,.1,.25),(1,10,10,.2)]:
            s=Solver(Parameters(cells=32,modes=48,beta=beta,capacity=B,attachment=K,release_time=tau))
            r=s.simulate(PulseSchedule([[0,2,3]]),5,dt,save_every=0)
            d=r['diagnostics']
            assert d['min_c']>=-1e-11 and d['min_q']>=-1e-11 and d['max_occupancy']<=1+1e-11
            assert d['max_mass_defect']<2e-9
            assert abs(d['final_budget_residual']-d['sum_signed_nonlinear_residual'])<2e-11
            rows.append(dict(beta=beta,capacity=B,attachment=K,release_time=tau,dt=dt,
                             min_c=d['min_c'],max_occupancy=d['max_occupancy'],mass_defect=d['max_mass_defect']))
    save_table('physical_bounds',rows)
    return {'cases':len(rows),'largest_mass_defect':max(x['mass_defect'] for x in rows),
            'maximum_occupancy':max(x['max_occupancy'] for x in rows)}


def check_coupled_rate_refinement():
    base=Parameters(cells=48,modes=512,beta=.5,dispersion=.02)
    schedule=PulseSchedule([[0,1,1]])
    reference_solver=Solver(base)
    reference=reference_solver.simulate(schedule,5,.02,save_every=0)
    rows=[]
    for m in [8,16,32,64,128]:
        s=Solver(replace(base,modes=m))
        run=s.simulate(schedule,5,.02,save_every=0)
        # Exact common quantile partition of the TWO discrete rate measures.
        wm=np.cumsum(s.w);wr=np.cumsum(reference_solver.w)
        wm[-1]=wr[-1]=1.0
        edges=np.unique(np.r_[0,wm,wr]);du=np.diff(edges);u=(edges[:-1]+edges[1:])/2
        im=np.searchsorted(wm,u);ir=np.searchsorted(wr,u)
        theta=run['q_final']/s.Q;theta_ref=reference['q_final']/reference_solver.Q
        full_error=s.h*(base.porosity*np.abs(run['c_final']-reference['c_final']).sum()
            +base.capacity*np.sum(np.abs(theta[:,im]-theta_ref[:,ir])*du))
        physical_error=s.h*(base.porosity*np.abs(run['c_final']-reference['c_final']).sum()
            +np.abs(run['q_final'].sum(axis=1)-reference['q_final'].sum(axis=1)).sum())
        eta=float(np.sum(du*np.abs(s.r[im]-reference_solver.r[ir])/np.maximum(s.r[im],reference_solver.r[ir])))
        # A priori bound C(t)=exp(Q*k_a*t/phi), inlet maximum one.
        bound=2*base.length*base.capacity*(np.exp(base.capacity*base.attachment*5/base.porosity)-1)*base.porosity/base.capacity*eta
        assert full_error<=bound+1e-9
        rows.append(dict(modes=m,physical_state_error=physical_error,internal_state_error=full_error,
                         relative_rate_cost=eta,reference_modes=512))
    save_table('coupled_rate_refinement',rows)
    assert rows[-1]['physical_state_error']<rows[0]['physical_state_error']/20
    return rows[-1]

def main():
    global OUT
    ap=argparse.ArgumentParser();ap.add_argument('--output',default='results/verification');args=ap.parse_args()
    OUT=Path(args.output);OUT.mkdir(parents=True,exist_ok=True)
    tests=[check_flux_and_validation,check_closed_exact,check_manufactured_time,
           check_manufactured_space,check_independent_mol,check_kernel_and_equilibrium,
           check_loading_integral,check_l1_contraction,check_physical_bounds,check_coupled_rate_refinement]
    status=[];start=time.perf_counter()
    for test in tests:
        print('Running',test.__name__,flush=True)
        try:
            result=test();status.append(dict(test=test.__name__,passed=True,result=result))
            print('  PASS',flush=True)
        except Exception as exc:
            status.append(dict(test=test.__name__,passed=False,error=repr(exc)))
            print('  FAIL',repr(exc),flush=True)
    REPORT.update(status=status,all_passed=all(t['passed'] for t in status),
        elapsed_seconds=time.perf_counter()-start,
        versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
        scope='Numerical verification and illustrative simulations; no experimental validation.')
    (OUT/'verification.json').write_text(json.dumps(REPORT,indent=2),encoding='utf-8')
    print(json.dumps({'all_passed':REPORT['all_passed'],'elapsed_seconds':REPORT['elapsed_seconds']},indent=2))
    if not REPORT['all_passed']:raise SystemExit(1)

if __name__=='__main__':main()

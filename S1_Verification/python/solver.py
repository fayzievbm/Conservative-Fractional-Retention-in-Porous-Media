"""Fully implicit conservative finite-volume solver; no solution clipping."""
import json
from dataclasses import asdict
from pathlib import Path
import platform
import time
import numpy as np
from retention_model import Parameters, rate_spectrum, time_grid

try:
    from scipy.linalg import solve_banded
except ImportError:
    solve_banded=None


def tridiagonal_solve(lower,diagonal,upper,rhs):
    if solve_banded is not None:
        ab=np.zeros((3,len(diagonal)))
        ab[0,1:]=upper; ab[1]=diagonal; ab[2,:-1]=lower
        return solve_banded((1,1),ab,rhs,check_finite=False)
    d=diagonal.copy(); b=rhs.copy()
    for i in range(1,len(d)):
        a=lower[i-1]/d[i-1]
        d[i]-=a*upper[i-1]; b[i]-=a*b[i-1]
    x=np.empty_like(b); x[-1]=b[-1]/d[-1]
    for i in range(len(d)-2,-1,-1): x[i]=(b[i]-upper[i]*x[i+1])/d[i]
    return x


class Solver:
    def __init__(self,parameters,rates=None,weights=None):
        self.p=parameters.validate()
        p=self.p; n=p.cells; self.h=p.length/n
        self.x=(np.arange(n)+0.5)*self.h
        if rates is None:
            rates,weights=rate_spectrum(p.beta,p.release_time,p.modes,p.quadrature)
        self.r=np.asarray(rates,dtype=float)
        self.w=np.asarray(weights,dtype=float)
        if self.r.ndim!=1 or self.r.shape!=self.w.shape or np.any(self.r<=0) or np.any(self.w<=0):
            raise ValueError('rates and weights must be positive matching vectors')
        if not np.all(np.isfinite(self.r)) or not np.all(np.isfinite(self.w)):
            raise ValueError('nonfinite spectrum')
        self.w=self.w/self.w.sum(); self.Q=p.capacity*self.w
        d=p.dispersion/self.h**2; a=p.velocity/self.h
        self.lower=np.full(n-1,-a-d)
        self.upper=np.full(n-1,-d)
        self.diagonal=np.full(n,a+2*d)
        self.diagonal[[0,-1]]-=d
        if p.boundary=='closed':
            self.lower[:]=-d; self.upper[:]=-d
            self.diagonal[:]=2*d; self.diagonal[[0,-1]]-=d

    def apply_transport(self,c):
        y=self.diagonal*c
        y[1:]+=self.lower*c[:-1]; y[:-1]+=self.upper*c[1:]
        return y

    def boundary_source(self,cin):
        b=np.zeros(self.p.cells)
        if self.p.boundary=='open': b[0]=self.p.velocity*cin/self.h
        return b

    def fluxes(self,c,cin):
        out=np.zeros(self.p.cells+1)
        out[1:-1]=self.p.velocity*c[:-1]-self.p.dispersion*np.diff(c)/self.h
        if self.p.boundary=='open':
            out[0]=self.p.velocity*cin;out[-1]=self.p.velocity*c[-1]
        return out

    def step(self,c,q,dt,cin,total_source=None,site_source=None):
        p=self.p
        if dt<=0 or cin<0 or not np.isfinite(dt+cin):
            raise ValueError('invalid time step or inlet concentration')
        s=np.zeros_like(c) if total_source is None else np.asarray(total_source)
        sj=np.zeros_like(q) if site_source is None else np.asarray(site_source)
        rhs=p.porosity*c+q.sum(axis=1)+dt*(self.boundary_source(cin)+s)
        numerator_base=q+dt*sj
        candidate=np.zeros_like(c)
        scale=p.nonlinear_atol+p.nonlinear_rtol*max(1.0,float(np.max(np.abs(rhs))))
        for iteration in range(1,p.max_iterations+1):
            a=p.attachment*candidate[:,None]
            denominator=1+dt*(a+self.r[None,:])
            qnew=(numerator_base+dt*a*self.Q[None,:])/denominator
            residual=p.porosity*candidate+qnew.sum(axis=1)+dt*self.apply_transport(candidate)-rhs
            if np.max(np.abs(residual))<=scale:
                break
            derivative=dt*p.attachment*(self.Q[None,:]*(1+dt*self.r)-numerator_base)/denominator**2
            correction=tridiagonal_solve(dt*self.lower,
                p.porosity+derivative.sum(axis=1)+dt*self.diagonal,
                dt*self.upper,-residual)
            candidate=candidate+correction
            if not np.all(np.isfinite(candidate)) or np.min(candidate)<-1e-10:
                raise RuntimeError('Nonlinear iteration lost nonnegativity; no clipping applied')
        else:
            raise RuntimeError('Nonlinear solve did not converge')
        if not np.all(np.isfinite(qnew)):
            raise RuntimeError('Nonfinite retained state')
        if total_source is None and site_source is None:
            if qnew.min() < -1e-10 or np.max(qnew/self.Q)>1+1e-10:
                raise RuntimeError('Physical bound violation; no clipping applied')
        return candidate,qnew,dict(iterations=iteration,
            residual_inf=float(np.max(np.abs(residual))),
            residual_signed_mass=float(self.h*residual.sum()),
            residual_absolute_mass=float(self.h*np.abs(residual).sum()))

    def simulate(self,schedule,final_time,dt,c0=None,q0=None,source=None,
                 save_every=1,snapshot_count=11):
        start=time.perf_counter(); p=self.p
        c=np.zeros(p.cells) if c0 is None else np.array(c0,dtype=float,copy=True)
        q=np.zeros((p.cells,len(self.r))) if q0 is None else np.array(q0,dtype=float,copy=True)
        if c.shape!=(p.cells,) or q.shape!=(p.cells,len(self.r)):
            raise ValueError('wrong initial-state shape')
        if not np.all(np.isfinite(c)) or not np.all(np.isfinite(q)):
            raise ValueError('initial states must be finite')
        if c.min()<0 or q.min()<0 or np.any(q>self.Q[None,:]):
            raise ValueError('initial state outside physical bounds')
        times=time_grid(final_time,dt,getattr(schedule,'events',()))
        snap_ids=set(np.linspace(0,len(times)-1,snapshot_count,dtype=int))
        history=[]; snapshots=[]; states=[]
        initial=self.h*(p.porosity*c+q.sum(axis=1)).sum()
        incoming=outgoing=external=0.0; signed_residual=absolute_residual=0.0
        extrema=dict(min_c=float(c.min()),min_q=float(q.min()),
                     max_occupancy=float((q/self.Q).max()))
        max_mass=max_nonlinear=0.0; max_iterations=0
        history.append([0.0,c[-1],initial,0,0,0,0,0,0,0])
        snapshots.append((0.0,c.copy(),q.copy()))
        if save_every:states.append((0.0,c.copy(),q.copy()))
        for n in range(1,len(times)):
            t0,t=times[n-1:n+1];step=t-t0
            cin=schedule.average(t0,t) if p.boundary=='open' else 0.0
            st,sq=(None,None) if source is None else source(t,self)
            c,q,info=self.step(c,q,step,cin,st,sq)
            flux=self.fluxes(c,cin)
            incoming+=step*flux[0];outgoing+=step*flux[-1]
            if st is not None: external+=step*self.h*np.asarray(st).sum()
            mass=self.h*(p.porosity*c+q.sum(axis=1)).sum()
            budget=mass-initial-incoming+outgoing-external
            signed_residual+=info['residual_signed_mass']
            absolute_residual+=info['residual_absolute_mass']
            max_mass=max(max_mass,abs(budget));max_nonlinear=max(max_nonlinear,info['residual_inf'])
            max_iterations=max(max_iterations,info['iterations'])
            extrema['min_c']=min(extrema['min_c'],float(c.min()))
            extrema['min_q']=min(extrema['min_q'],float(q.min()))
            extrema['max_occupancy']=max(extrema['max_occupancy'],float((q/self.Q).max()))
            history.append([t,c[-1],mass,incoming,outgoing,external,budget,
                            info['residual_inf'],info['iterations'],signed_residual])
            if n in snap_ids:snapshots.append((t,c.copy(),q.copy()))
            if save_every and (n%save_every==0 or n==len(times)-1):states.append((t,c.copy(),q.copy()))
        return dict(parameters=asdict(p),rates=self.r.copy(),weights=self.w.copy(),x=self.x.copy(),
            c_final=c,q_final=q,history=np.asarray(history),snapshots=snapshots,states=states,
            diagnostics=dict(**extrema,max_mass_defect=max_mass,max_nonlinear_residual=max_nonlinear,
                max_iterations=max_iterations,accumulated_residual_bound=absolute_residual,
                final_budget_residual=history[-1][6],sum_signed_nonlinear_residual=signed_residual,
                steps=len(times)-1,elapsed_seconds=time.perf_counter()-start))


def save_result(result,folder):
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
    meta=dict(parameters=result['parameters'],diagnostics=result['diagnostics'],
              python=platform.python_version(),numpy=np.__version__)
    (folder/'metadata.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')
    header='time,outlet_concentration,inventory,injected,recovered,external_source,mass_defect,nonlinear_residual,iterations,signed_residual_sum'
    np.savetxt(folder/'history.csv',result['history'],delimiter=',',header=header,comments='')
    np.savez_compressed(folder/'states.npz',x=result['x'],rates=result['rates'],weights=result['weights'],
        c_final=result['c_final'],q_final=result['q_final'],
        snapshot_times=np.array([s[0] for s in result['snapshots']]),
        snapshot_c=np.array([s[1] for s in result['snapshots']]),
        snapshot_q=np.array([s[2] for s in result['snapshots']]))

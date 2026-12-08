"""Finite-capacity retention with a positive Mittag-Leffler release spectrum.

The core solver uses dimensionless variables (phi=L=v=1 for an open column).
The Parameters class also supports dimensional coefficients.
"""
from dataclasses import dataclass, asdict
import numpy as np


@dataclass(frozen=True)
class Parameters:
    cells: int = 100
    length: float = 1.0
    porosity: float = 1.0
    velocity: float = 1.0
    dispersion: float = 0.01
    capacity: float = 1.0
    attachment: float = 1.0
    beta: float = 0.7
    release_time: float = 1.0
    modes: int = 64
    quadrature: str = 'gauss'
    boundary: str = 'open'
    nonlinear_atol: float = 2e-13
    nonlinear_rtol: float = 2e-13
    max_iterations: int = 60

    def validate(self):
        if not isinstance(self.cells, int) or self.cells < 2:
            raise ValueError('cells must be an integer >= 2')
        if not isinstance(self.modes, int) or self.modes < 1:
            raise ValueError('modes must be a positive integer')
        for name in ['length','porosity','dispersion','capacity','release_time',
                     'nonlinear_atol','nonlinear_rtol']:
            if not np.isfinite(getattr(self,name)) or getattr(self,name) <= 0:
                raise ValueError(name+' must be finite and positive')
        if not 0 < self.beta <= 1:
            raise ValueError('beta must lie in (0, 1]')
        if not np.isfinite(self.attachment) or self.attachment < 0:
            raise ValueError('attachment must be finite and nonnegative')
        if self.boundary not in ['open','closed']:
            raise ValueError('boundary must be open or closed')
        if not np.isfinite(self.velocity):
            raise ValueError('velocity must be finite')
        if self.boundary == 'open' and not self.velocity > 0:
            raise ValueError('an open column requires positive velocity')
        if self.boundary == 'closed' and self.velocity != 0:
            raise ValueError('the supported closed benchmark has zero velocity')
        if self.quadrature not in ['gauss','midpoint']:
            raise ValueError('quadrature must be gauss or midpoint')
        if not isinstance(self.max_iterations,int) or self.max_iterations < 1:
            raise ValueError('max_iterations must be a positive integer')
        return self


def rate_quantile(u, beta, tau=1.0):
    u = np.asarray(u, dtype=float)
    if not 0 < beta <= 1 or not tau > 0 or np.any((u <= 0)|(u >= 1)):
        raise ValueError('invalid rate-quantile arguments')
    if beta == 1:
        return np.full_like(u,1.0/tau)
    angle=np.pi*beta
    # Log evaluation avoids unnecessary overflow for broad distributions.
    lr=(np.log(np.sin(angle*u))-np.log(np.sin(angle*(1-u))))/beta-np.log(tau)
    r=np.exp(lr)
    if not np.all(np.isfinite(r)):
        raise ValueError('release spectrum exceeds floating-point range')
    return r


def rate_spectrum(beta, tau, modes, method='gauss'):
    if beta == 1.0:
        return np.array([1.0/tau]), np.ones(1)
    if method == 'gauss':
        z,w=np.polynomial.legendre.leggauss(modes)
        u=(z+1)/2
        w=w/w.sum()
    elif method == 'midpoint':
        u=(np.arange(modes)+0.5)/modes
        w=np.full(modes,1.0/modes)
    else:
        raise ValueError('unknown quadrature')
    r=rate_quantile(u,beta,tau)
    return r,w/w.sum()


def kernel(t,r,w):
    return np.exp(-np.outer(np.asarray(t,dtype=float),r))@w


def equilibrium(c,capacity,attachment,beta,tau):
    x=np.asarray(c,dtype=float)*attachment*tau
    if np.any(x<0): raise ValueError('concentration must be nonnegative')
    y=x**beta
    return capacity*y/(1+y)


class PulseSchedule:
    """Nonnegative piecewise-constant input; intervals are [start,end)."""
    def __init__(self, intervals):
        self.intervals=[tuple(map(float,v)) for v in intervals]
        last=-np.inf
        for start,end,value in self.intervals:
            if not all(np.isfinite([start,end,value])) or start<0 or end<=start or value<0:
                raise ValueError('invalid injection interval')
            if start < last: raise ValueError('injection intervals must be ordered and disjoint')
            last=end
    def integral(self,a,b):
        return sum(value*max(0.0,min(b,end)-max(a,start))
                   for start,end,value in self.intervals)
    def average(self,a,b):
        if b<=a: raise ValueError('time interval must be positive')
        return self.integral(a,b)/(b-a)
    @property
    def events(self):
        return [x for start,end,_ in self.intervals for x in (start,end)]


def time_grid(final_time,dt,events=()):
    if final_time<=0 or dt<=0 or not np.isfinite(final_time+dt):
        raise ValueError('time and dt must be positive and finite')
    base=np.arange(int(np.floor(final_time/dt))+1,dtype=float)*dt
    nodes=sorted([*base,final_time,*[e for e in events if 0<=e<=final_time]])
    keep=[0.0]
    for t in nodes:
        if t-keep[-1] > 8*np.finfo(float).eps*max(final_time,np.finfo(float).tiny):
            keep.append(float(t))
    keep[-1]=float(final_time)
    return np.array(keep)

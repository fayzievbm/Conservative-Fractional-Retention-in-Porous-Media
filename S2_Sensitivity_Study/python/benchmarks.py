"""Analytical and manufactured references independent of the BE update."""
import numpy as np


def closed_single_rate(t,total=1.0,porosity=1.0,capacity=1.0,attachment=2.0,rate=0.5):
    a=attachment/porosity
    b=a*(total+capacity)+rate
    d=a*total*capacity
    disc=np.sqrt(b*b-4*a*d)
    lo=2*d/(b+disc);hi=(b+disc)/(2*a)
    z=np.exp(-disc*np.asarray(t))
    q=lo*(1-z)/(1-(lo/hi)*z)
    return (total-q)/porosity,q


def exact_manufactured(t,solver):
    h=solver.h; x=solver.x; k=2*np.pi/solver.p.length
    cosmean=np.cos(k*x)*np.sinc(k*h/(2*np.pi))
    U=np.exp(-t)*cosmean
    b=0.1/(1+solver.r)
    c=1+0.1*U
    q=solver.Q[None,:]*(0.25+U[:,None]*b[None,:])
    cdot=-0.1*U
    qdot=-solver.Q[None,:]*U[:,None]*b[None,:]
    return c,q,cdot,qdot


class ManufacturedInput:
    events=()
    def average(self,a,b):
        return 1+0.1*(np.exp(-a)-np.exp(-b))/(b-a)


def manufactured_source(t,solver,discrete=False):
    p=solver.p;h=solver.h;x=solver.x;k=2*np.pi/p.length
    c,q,cdot,qdot=exact_manufactured(t,solver)
    if discrete:
        f=p.attachment*c[:,None]*(solver.Q-q)-solver.r*q
        sj=qdot-f
        total=p.porosity*cdot+qdot.sum(axis=1)+solver.apply_transport(c)-solver.boundary_source(1+0.1*np.exp(-t))
        return total,sj
    U=np.exp(-t)*np.cos(k*x)*np.sinc(k*h/(2*np.pi))
    V=np.exp(-t)*np.sin(k*x)*np.sinc(k*h/(2*np.pi))
    U2=np.exp(-2*t)*(0.5+0.5*np.cos(2*k*x)*np.sinc(k*h/np.pi))
    b=0.1/(1+solver.r)
    f=solver.Q[None,:]*(p.attachment*(0.75+(0.075-b)*U[:,None]-0.1*b*U2[:,None])
                         -solver.r*(0.25+b*U[:,None]))
    sj=qdot-f
    total=-(0.1*p.porosity+np.sum(solver.Q*b))*U-0.1*p.velocity*k*V+0.1*p.dispersion*k*k*U
    return total,sj


def state_l1(solver,c,q,cref,qref):
    return solver.h*(solver.p.porosity*np.abs(c-cref).sum()+np.abs(q-qref).sum())

"""Thermal charge-current response to a subset of hard weak collisions. See angular.md."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit, roots_legendre
from scipy.stats import qmc

HERE = Path(__file__).resolve().parent
G = .55
DATA, = [r for r in json.loads((HERE/'plasma.json').read_text()) if r['n']==48
         and r['xi']==4.5 and r['response']==1. and r['end']==2.8]
MD2 = DATA['final']['debye2']
MASS = dict(mean=DATA['W_mass2'],last=DATA['final']['W_mass2'],
            heavy=DATA['highest']['W_mass2'])
DRIFT = json.loads((HERE/'drift.json').read_text())
BATCHES, POWER = 8, 18


def bins(refine):
    """p/T shells. Integrate f(1-f) in the norm to p/T=100, where the tail is negligible."""
    parts = [(0.,.5,20),(.5,1.,10),(1.,9.,32),(9.,15.,12),(15.,24.,6),(24.,36.,4)]
    edges = np.concatenate([np.linspace(a,b,n*refine,endpoint=False) for a,b,n in parts]+[[36.]])
    x,w = roots_legendre(24)
    width = np.diff(np.r_[edges,100.])
    p = edges[:,None]+width[:,None]*(x[None,:]+1)/2
    mass = width*((p*p*expit(p)*expit(-p))@w)/np.pi**2
    # Four external helicity states. The common angular 1/3 has canceled.
    if abs(mass.sum()-1/3)>1.e-13:
        raise ArithmeticError('Norm of the current source')
    return edges,mass


def event(u,T,cut):
    """Importance sampling exp(-p/(5T)), with the polar cut integrated in the bounds."""
    x,y,b,z,phi = u.T
    x,y = -5*np.log(x),-5*np.log(y)
    z = .25+.5*z
    # At fixed incoming p and scattering angle a minimum partner
    # momentum is necessary to clear the cut even for head-on collisions.
    importance = 25*np.exp((x+y)/5)
    floor = cut/(4*T*T*x*np.minimum(z,1-z))
    y += floor
    Q = floor/y
    b = Q+(1-Q)*b                    # (1 - cos incoming angle)/2
    s = 4*x*y*b                      # Mandelstam s in T^2
    a = x-(x-y)*z+np.sqrt(4*x*y*(1-b)*z*(1-z))*np.cos(2*np.pi*phi)
    r = x+y-a
    f = [expit(-p) for p in (x,y,a,r)]
    F = f[0]*f[1]*(1-f[2])*(1-f[3])
    reverse = f[2]*f[3]*(1-f[0])*(1-f[1])
    if max(abs(F-reverse))>1.e-14:
        raise ArithmeticError('Detailed balance')
    # Divide out T^3 from both the collision form and the norm.
    W = (T**3/(4*np.pi**4*len(u)))*(x*y)**2*importance*F
    W *= (1-Q)*.5*2*b*G**4*(T*T*s)/(16*np.pi)
    # Six spatial direction cosines from the Lorentz products. Both
    # the charge times in/out signs and the factor two enter the form.
    p = x,y,a,r
    pairs = [(0,1,1.),(2,3,1.),(0,2,z),(1,3,z),(0,3,1-z),(1,2,1-z)]
    off = [(i,j,(-1)**(i+j)*(1-s*q/(2*p[i]*p[j]))) for i,j,q in pairs]
    vel = 4+2*sum(c for _,_,c in off)
    mom = 4*((x-r)**2+s*(1-z))
    # A common momentum boost must be a null mode before radial binning.
    boost = sum(k*k for k in p)+2*sum(c*p[i]*p[j]*(-1)**(i+j+(i>=2)+(j>=2))
                                      for i,j,c in off)
    if np.max(abs(boost)/(x+y)**2)>1.e-12 or vel.min()<-1.e-11:
        raise ArithmeticError('Momentum conservation or angular signs')
    first = 2*b*(1-y*z/a+y*(1-z)/r)  # v1 dotted into the angular change
    return p,off,vel,mom,first,z,T*T*s,W


def matrix(index,off,W,n):
    """All radial matrix elements in the charge-odd sector of l=1."""
    def count(i,j,coeff):
        return np.bincount(index[i]*n+index[j],weights=coeff,minlength=n*n).reshape(n,n)
    half = sum(count(i,j,W*c) for i,j,c in off)
    return half+half.T+sum(count(i,i,W) for i in range(4))


def batch(T,cut,masses,refine,batches=BATCHES,power=POWER):
    edges,norm = bins(refine)
    matrices = {name:[] for name in masses}
    moments = {name:[] for name in masses}
    for k in range(batches):
        u = qmc.Sobol(5,scramble=True,bits=30,seed=749+k).random_base2(power)+2.**-31
        p,off,vel,mom,first,z,s,W = event(u,T,cut)
        index = [np.searchsorted(edges,q,side='right')-1 for q in p]
        for name,m2 in masses.items():
            direct = W/(m2+s*z)**2
            pair = [direct,direct*(1-z)**2]
            K = np.array([matrix(index,off,w,len(edges)) for w in pair])
            rates = np.array([w@vel/norm.sum() for w in pair])
            if np.max(abs(K.sum(axis=(1,2))/norm.sum()/rates-1))>1.e-10:
                raise ArithmeticError('Constant profile failed')
            matrices[name].append(K)
            moments[name].append([*rates,direct@mom/(7*np.pi**2/15),12*(direct@first)])
    return {key:solve(T,masses[key],cut,norm,np.array(matrices[key]),np.array(moments[key]))
            for key in masses}


def solve(T,m2,cut,norm,K,moments):
    weights = np.sqrt(norm)
    z = weights/np.linalg.norm(weights)
    A = K.mean(axis=0)/np.outer(weights,weights)
    val,U = np.linalg.eigh(A)
    if val.min() < -1.e-12*val.max():
        raise ArithmeticError('Indefinite collision matrix')
    val = np.maximum(val,0.)
    d = (z@U)**2
    direct,cross,boost,first = moments.mean(axis=0)
    if abs(first/direct-1)>.005:
        raise ArithmeticError('One-leg projection')
    full = (8*direct+cross)/9
    spectrum = d*np.array([[8.],[1.]])/9
    if abs(np.sum(spectrum*val)/full-1)>1.e-11 or abs(spectrum.sum()-1)>1.e-11:
        raise ArithmeticError('Response normalization')
    def response(t):
        return np.sum(spectrum*np.exp(-val*t))
    def state(t):
        keep = spectrum*np.exp(-val*t)
        return dict(eta=t,current=keep.sum(),free_energy=response(2*t),
                    local_rate=np.sum(keep*val)/keep.sum())
    # Direct reactions alone, e.g. in a model with several partners
    # per state. For d equivalent partners multiply time by d.
    def direct_response(t):
        return np.sum(d[0]*np.exp(-val[0]*t))
    omega2 = MD2/3
    error = moments.std(axis=0,ddof=1)/np.sqrt(len(moments))
    out = dict(T=T,W2=m2,minimum_transfer2=cut,bins=len(z),
               direct=direct,cross=cross,projection=full,
               se=dict(zip(('direct','cross','momentum_drift_check','first_leg'),error)),
               momentum_drift_check=boost,first_leg=first,
               direct_current=[direct_response(c/direct) for c in (1.,3.,10.,100.,1000.)],
               direct_six=6*direct,direct_eight=8*direct,
               fast_drive=np.sum(spectrum*val*omega2/(val*val+omega2)),
               fastest=val.max(),slow_weight=spectrum[val<.001*full].sum(),
               half_time=brentq(lambda t:response(t)-.5,0.,20/full),
               depths=[state(c/full) for c in (1.,3.,10.,100.,1000.)],
               late=[state(t) for t in (1.e6,1.e7,1.e8,1.e9,2.4e9)])
    return out


def checks():
    # Integral of the crossed angular factor, before restricting the angles.
    node,w = roots_legendre(64)
    z = .5*(node+1)
    error = 0.
    for y in (.1,.5,1.,3.,10.,30.):
        exact = (y*y+2*y-2*(1+y)*np.log1p(y))/y**3
        actual = .5*w@((1-z)**2/(1+y*z)**2)
        error = max(error,abs(actual/exact-1))
    if error>1.e-10:
        raise ArithmeticError('Crossed channel angular distribution')
    return error


def scan(T,refine,power):
    tag = format(T,'.2f')+' '
    trials = batch(T,4*MD2,MASS,refine,power=power)
    trials.update(batch(T,9*MD2,{'tight':MASS['heavy']},refine,power=power))
    # The susceptibility of the restricted 36-state gas in equilibrium.
    trials.update(batch(T,4*(.75*G**2*T**2),{'thermal':MASS['mean']},refine,power=power))
    return {tag+k:v for k,v in trials.items()}


def main():
    runs = {}
    refinements = {}
    for T in (1.3,1.5,1.65):
        main_set = scan(T,2,POWER)
        coarse = scan(T,1,POWER-2)
        for key,row in main_set.items():
            old = coarse[key]
            test = dict(projection=old['projection'],half_time=old['half_time'],
                        current=[z['current'] for z in old['depths']])
            refinements[key] = test
            if (abs(row['projection']/old['projection']-1)>.003 or
                abs(row['half_time']/old['half_time']-1)>.003 or
                max(abs(u['current']-v['current']) for u,v in
                    zip(row['depths'][:3],old['depths'][:3]))>.002):
                raise ArithmeticError('Refinement failed',key)
            print(key,row['direct'],row['cross'],row['projection'],
                  row['depths'][2]['current'],row['depths'][2]['free_energy'],flush=True)
        runs.update(main_set)
    for old,key in [('mean','1.30 mean'),('hot','1.65 mean'),('last','1.30 last'),
                    ('heavy','1.30 heavy'),('tight','1.30 tight')]:
        if abs(runs[key]['momentum_drift_check']/DRIFT[old]['rate']-1)>.002:
            raise ArithmeticError('Momentum cross-check',old)
    output = dict(g=G,debye2=MD2,drive_omega2=MD2/3,
                  batches=BATCHES,points_per_batch=2**POWER,depths=[1,3,10,100,1000],
                  crossed_error=checks(),runs=runs,coarse=refinements)
    (HERE/'angular.json').write_text(json.dumps(output,indent=1,allow_nan=False)+'\n')


if __name__=='__main__':
    main()

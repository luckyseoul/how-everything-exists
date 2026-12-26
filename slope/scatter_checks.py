"""Local invariants, external rate quadrature, and limits independent of timing."""
import json
import numpy as np
from scipy.optimize import brentq
from scatter import Gas, HERE, STAT, cases
from evaporation import hard


def kernel(options):
    gas=Gas(cut=24.,**options)
    rng=np.random.default_rng(73)
    f=rng.uniform(.02,.4,gas.w.shape)
    y=np.r_[(gas.w*f).ravel(),[2.,3.,4.]]
    v=rng.normal(size=y.shape)*y
    rate=gas.call(y)
    norm=np.linalg.norm
    h=1.e-5
    finite=(gas.call(y+h*v)-gas.call(y-h*v))/(2*h)
    balance=np.r_[gas.equilibrium(1.37).ravel(),np.zeros(3)]
    out=dict(energy=abs(rate@gas.energy)/(abs(rate)@gas.energy),
             number=abs(rate.sum())/abs(rate).sum(),
             entropy=np.log(1/f+STAT[:,None]).ravel()@rate[:-3],
             equilibrium=norm(gas.call(balance)),
             fold=norm(rate-gas.call(y,2))/norm(rate),
             jacobian=norm(gas.call(y,1)@v-finite)/norm(finite))
    if (max(out[k] for k in ('energy','equilibrium','fold'))>1e-12 or
            out['entropy']<=0 or out['jacobian']>1.e-7):
        raise ArithmeticError(out)
    return out


def compare(dp):
    g=Gas(dp=dp,**cases()['channels']['hard'])
    y=np.r_[g.equilibrium(g.Tref).ravel(),[1.,0.,0.]]
    rate=-g.call(y)[-3]/g.Tref
    exact=hard(1/g.Tref,g.params['gs'],g.params['yb'],g.params['hard_cut'])
    if abs(rate/exact-1)>.04:
        raise ArithmeticError('Thermal hard rate')
    return dict(dp=dp,rate=rate,quadrature=exact,relative=rate/exact-1)


def number_limit():
    g=Gas(split=0.)
    reference=g.equilibrium(brentq(lambda t:g.equilibrium(t).sum(axis=0)@g.p-g.E,.15,5.))
    # All rest energies are one in this contact test. Every net
    # conversion from a reservoir increases gas count by one.
    lower=g.y.sum()-(1-g.minimum)*g.E
    upper=reference.sum()
    if lower<1.02*upper:
        raise ArithmeticError('Count bound')
    return dict(initial=g.y[:-3].sum(),minimum_at_target=lower,maximum_equilibrium=upper,
                DN_lower=.5*(lower/upper-1))


def floor(name,options,nu):
    g=Gas(**options)
    eta9=brentq(lambda t:g.x(t)-9,0,g.dt)
    c=g.y[-1]*g.energy[-1]/g.E
    depth=max(0.,np.log(c/(1-g.minimum)))
    return dict(name=name,x0=g.x(0),minimum=g.minimum,current=c,
                release=1-np.exp(-depth),depth=depth,available=g.dt-eta9,
                rate=depth/(g.dt-eta9),epsilon=depth/(nu*(g.dt-eta9)))


def main():
    opts=cases()['channels']
    runs=dict(contact=kernel({}),hard=kernel(opts['hard']),closed=kernel(dict(split=0.)),
              drift=kernel(dict(opts['hard'],drift=.01)))
    if runs['closed']['number']>1.e-12:
        raise ArithmeticError('Number conservation')
    nu=json.loads((HERE/'drift.json').read_text())['mean']['rate']
    names=['early16','early24','hard','late16','late24','late48']
    out=dict(kernels=runs,thermal_limit=[compare(dp) for dp in (.5,.25,.125)],
             count=number_limit(),floor=[floor(k,opts[k],nu) for k in names])
    print(out)
    (HERE/'scatter_checks.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')


if __name__=='__main__':
    main()

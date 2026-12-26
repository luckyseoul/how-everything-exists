"""Initial damping of a charge-odd lepton momentum perturbation.
Same tree reaction and hard cuts as hard_rate.py. See scatter.md.
"""
import json
from pathlib import Path
import numpy as np
from scipy.special import expit, roots_legendre, gammaincinv
from scipy.stats import qmc

HERE=Path(__file__).resolve().parent
G=.55


def estimate(temp,w2,cut,power):
    # Sample p with density p^2 exp(-p/T)/(2T^3), using inverse CDF.
    # f_FD / exp(-p/T) = 1-f_FD.
    means=[]
    for seed in range(8):
        p,k,b,t,phi=qmc.Sobol(5,seed=341+seed).random_base2(power).T
        p=temp*gammaincinv(3,p)
        k=temp*gammaincinv(3,k)
        v=2*b
        s=2*p*k*v
        z=.25+.5*t
        a=p-(p-k)*z+np.sqrt(2*p*k*(2-v)*z*(1-z))*np.cos(2*np.pi*phi)
        r=p+k-a
        # Δ=(p1-p2+p3-p4)=2(p1-p4) for the isospin signs +,-,-,+.
        d2=4*((p-r)**2+s*(1-z))
        angular=.5*(s*np.minimum(z,1-z)>=cut)*v*G**4*s/(16*np.pi*(w2+s*z)**2)
        raw=angular*expit(p/temp)*expit(k/temp)*expit(a/temp)*expit(r/temp)
        means.append((temp**3/np.pi**2)**2*np.mean(raw*d2))
    # 4 states times integral d^3p p^2 f(1-f)/(2pi)^3.
    scale=4*(7*np.pi**2/60)*temp**5
    return np.mean(means)/scale,np.std(means,ddof=1)/np.sqrt(8)/scale


def main():
    data=json.loads((HERE/'plasma.json').read_text())
    base,=[r for r in data if r['n']==48 and r['xi']==4.5 and r['response']==1 and r['end']==2.8]
    d2=base['final']['debye2']
    masses=[base['final']['W_mass2'],base['W_mass2'],base['highest']['W_mass2']]
    out={}
    for tag,i,temp,cut in [('last',0,1.3,4),('mean',1,1.3,4),('heavy',2,1.3,4),
                           ('tight',2,1.3,9),('hot',1,1.65,4),('cool',1,1.,4)]:
        w2=masses[i]
        rate,err=estimate(temp,w2,cut*d2,17)
        coarse,_=estimate(temp,w2,cut*d2,15)
        out[tag]=dict(T=temp,W2=w2,minimum_transfer2=cut*d2,rate=rate,se=err,coarse=coarse)
        print(tag,rate,err,flush=True)
    p,w=roots_legendre(128)
    value=w@(20*(20*(p+1))**4*expit(20*(p+1))*expit(-20*(p+1)))/(2*np.pi**2)
    if abs(value-7*np.pi**2/60)>1e-10 or not all(
        r['se']<.005*r['rate'] and abs(r['coarse']/r['rate']-1)<.01 for r in out.values()):
        raise ArithmeticError('Drift quadrature')
    (HERE/'drift.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')


if __name__=='__main__':
    main()

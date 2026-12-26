"""Switch to the six-group gas using the projected rate instead of a fitted multiplier."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json

import numpy as np
from scipy.stats import qmc
from scatter import HERE,Gas,solve


def load(name):
    return json.loads((HERE/(name+'.json')).read_text())


@lru_cache(maxsize=3)
def coefficients(n,h,W2,cut,power,seed):
    # The remapped light spectrum f has values at h,2h,...,nh and
    # jumps at 1.5h,...,(n+.5)h. At k>last edge f=0. Group collisions
    # by occupied bins once. The Pauli term is quadratic in f.
    p=(np.arange(n)+1.5)*h
    A=np.zeros((n,n))
    B=np.zeros((n,n,n))
    kmax=2*p[-1]
    u=qmc.Sobol(4,seed=seed).random_base2(power)
    k=kmax*u[:,0]**2
    v=2*u[:,1]
    z=.25+.5*u[:,2]
    az=np.cos(2*np.pi*u[:,3])
    root=np.sqrt(2*k*(2-v)*z*(1-z))*az
    w=2*kmax*u[:,0]*k**2*v*.5*.55**4/(32*np.pi**3*len(u))
    def bins(x):
        return np.clip((x/h+.5).astype(int)-1,0,n)
    def pair(left,right,r):
        return np.bincount(left*(n+1)+right,r,minlength=(n+1)**2).reshape(n+1,n+1)[:n,:n]
    for i,a in enumerate(p):
        s=2*a*k*v
        c=a*(1-z)+k*z+np.sqrt(a)*root
        d=a+k-c
        dot=v*(1-k*z/c+k*(1-z)/d)
        r=w*s*dot/(W2+s*z)**2*(s*np.minimum(z,1-z)>=cut)
        j,l,b=bins(k),bins(c),bins(d)
        A[i]=np.bincount(j,r,minlength=n+1)[:n]
        B[i]=pair(l,b,r)-pair(j,l,r)-pair(j,b,r)
    # Symmetrize the last two indices to simplify derivatives.
    return p*p,A,.5*(B+B.swapaxes(1,2))


class Recovery(Gas):
    def __init__(self,grid=48,mode='block',power=15,seed=451,partners=8.,heavy=False,**kw):
        super().__init__(grid=grid,alternate=grid==48,higgs=0.,current=0.,weak=0.,decay=1.,**kw)
        r=load('active_modes')[str(grid)]
        rates=load('weak_rate')['heavy' if heavy else str(grid)]
        if mode=='block':
            # Include E in the exchanging block. Keep the static Gauss
            # solution aside. Only the balance of gauge energy can decay.
            self.y[-2]-=r['electric']
            self.locked=r['static']
            self.y[-1]=r['mobile']
        elif mode=='current':
            self.locked=r['X']
            self.y[-1]=r['Y']
        else:
            raise ValueError(mode)
        self.multiplier=partners*(2 if mode=='current' else 1)
        self.W2=rates['W2']
        self.cut=rates['minimum_transfer2']
        self.coeff=coefficients(self.n,self.dp,self.W2,self.cut,power,seed)
        self.scales[-1]=self.rate(self.y)[0]
        del self.params['drift']
        self.params.update(mode=mode,partners=partners,power=power,seed=seed,heavy=heavy,
                           W2=self.W2,transfer_cut=self.cut,static=self.locked,initial_loss=self.scales[-1])
        if min(self.y)<0 or abs(self.y@self.energy+self.locked-self.E)>1.e-8:
            raise ArithmeticError('Initial allocation')

    def rate(self,y,jac=False):
        f=y[:self.n]/self.w[0]
        w,A,B=self.coeff
        edge=w*(f-np.r_[f[1:],0.])
        norm=edge.sum()
        b=B@f
        kernel=(A+b)@f
        nu=edge@kernel/norm
        if not jac:
            return self.multiplier*nu,None
        grad=w*(kernel-nu)
        grad[1:]-=grad[:-1].copy()
        grad+=edge@(A+2*b)
        return self.multiplier*nu,self.multiplier*grad/(norm*self.w[0])

    def call(self,y,jac=0):
        if self.scales[-1]==0:
            return super().call(y,jac)
        nu,dnu=self.rate(y,jac==1)
        if not np.isfinite(nu) or nu<=0:
            raise ArithmeticError('Invalid projected rate')
        old=self.scales[-1]
        self.scales[-1]=nu
        try:
            out=super().call(y,jac)
        finally:
            self.scales[-1]=old
        if jac==1:
            # The extra collision term is linear in the last reservoir.
            out[:,:self.n]+=np.outer(out[:,-1],(y[-1]/nu)*dnu)
        return out

    def measure(self,y):
        return dict(super().measure(y),rate_if_active=self.rate(y)[0])


def test():
    g=Recovery(grid=16,hard_cut=3.)
    y=g.y.copy()
    v=np.random.default_rng(5).normal(size=len(y))*y
    eps=1.e-5
    d=(g.call(y+v*eps)-g.call(y-v*eps))/(2*eps)
    norm=np.linalg.norm
    error=norm(g.call(y,1)@v-d)/norm(d)
    if error>1.e-7 or abs(g.energy@g.call(y))>1.e-10:
        raise ArithmeticError('Variable-rate Jacobian or energy')
    return error


def job(item):
    name,options=item
    kwargs=dict(hard_cut=3.,onset=3.4)
    kwargs.update(options)
    r=solve(name,gas_class=Recovery,release_budget=True,**kwargs)
    r['onset']=kwargs['onset']
    return r


def main():
    cases=dict(block={},current=dict(mode='current'),points=dict(power=17,seed=625),
               finer=dict(dp=.25),late=dict(onset=9.),heavy=dict(heavy=True),
               single=dict(partners=1.),hardest=dict(hard_cut=8.),
               held_hardest=dict(hard_cut=8.,mode='current'),
               both=dict(hard_cut=8.,heavy=True,onset=9.),
               small=dict(grid=16),medium=dict(grid=24))
    error=test()
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows=dict(zip(cases,pool.map(job,cases.items())))
    data=dict(jacobian=error,runs=rows)
    (HERE/'recovery.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')


if __name__=='__main__':
    main()

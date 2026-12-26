"""Energy-conserving isotropic collision model. See scatter.md.
Run with OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1.
"""
import ctypes as ct
import json
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root

import slope

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE/'handoff_gas.json').read_text())
ROW = json.loads((HERE/'weak.json').read_text())['settled']['4.5']['run']
D = ROW['dark']
DEG = np.array([36,12,42,4,6,18])
STAT = np.array([-1,-1,-1,1,1,1])
GSTAR = (DEG*np.where(STAT>0,1.,7/8)).sum()
assert GSTAR==slope.GHI


def build():
    with tempfile.TemporaryDirectory() as td:
        so=td+'/collisions.so'
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fPIC','-shared',
                        str(HERE/'scatter.cpp'),'-o',so],check=True)
        fun=ct.CDLL(so).rates
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fun.argtypes=[ct.c_int,ct.c_double,ct.c_int,arr,arr,arr,ct.c_int]
    fun.restype=None
    return fun


KERNEL=build()


def shells(source,p,w):
    """Move fine bins to common massless grid preserving number and kinetic energy."""
    dp=source['dp']
    k=dp*(.5+np.arange(len(source['f'])))
    v=k*k+(dp**2/12 if source['weight']=='shell' else 0.)
    y=source['states']*dp/(2*np.pi**2)*v*np.asarray(source['f'])
    assert np.isclose(y.sum(),source['number']) and np.isclose(y@k,source['E0'])
    if y[k>p[-1]]@k[k>p[-1]]>1e-9:
        raise ValueError('Raise momentum cutoff')
    f=np.clip(k/p[0]-1,0,len(p)-1)
    a=f.astype(int)
    raw=np.bincount(a,y*(1-f+a),minlength=len(p))
    raw+=np.bincount(np.minimum(a+1,len(p)-1),y*(f-a),minlength=len(p))
    # Project away the small moment defect from modes below p[0], with
    # bounds from Pauli exclusion and weights favoring populated shells.
    basis=np.array([np.ones_like(p),p])
    def project(z):
        return np.clip(raw*(1+z@basis),0.,w)
    target=np.array([source['number'],source['E0']])
    r=root(lambda z:basis@project(z)-target,[0.,0.])
    if np.max(abs(r.fun))>1.e-9:
        raise ArithmeticError('Cannot remap both moments')
    return project(r.x)


def clock(E,x0):
    # Kinetic energy proportional to a^-6 plus total radiation E+D.
    # Calibrate K with the previous visible-kinetic equality. Stop when
    # *all* radiation equals K, slightly before the visible-only equality.
    h2=(ROW['H_end_GeV']/slope.GEV)**2/3
    A=h2*ROW['heat']*np.exp(2*ROW['fall'])
    B=h2*(E+D)
    a02=np.exp(2*x0)
    v0=np.sqrt(A+B*a02)
    dt=(A/B-a02)/(np.sqrt(2*A)+v0)
    return dt,lambda t:.5*np.log(a02+t*(2*v0+B*t))


class Gas:
    def __init__(self,grid=48,dp=.5,cut=32.,mass=1.,scatter=1.,split=1.,
                 higgs=1.,weak=1.,current=1.,locked=0.,hard_cut=0.,decay=0.,
                 gs=.6872,yb=.00844,drift=0.,alternate=False):
        self.params={k:v for k,v in locals().items() if k!='self'}
        src=json.loads((HERE/f'match_{grid}.json').read_text()) if alternate else DATA[str(grid)]
        self.E=src['energy']['total']
        self.minimum=(1+D/self.E)/(1+slope.LIMIT/slope.LEFTOVER)
        self.dt,self.x=clock(self.E,src['x'])
        self.n=round(cut/dp)
        self.dp=dp
        self.rest=round(mass/dp)
        self.p=p=dp*np.arange(1,self.n+1)
        self.Tref=(30*self.E/(GSTAR*np.pi**2))**.25
        self.scales=np.array([scatter,split,higgs,weak,current,hard_cut,decay,gs,yb,self.Tref,drift],float)
        if (current and drift) or (hard_cut and higgs) or (decay and (weak or self.rest%2 or self.rest>self.n)):
            raise ValueError('Use one channel per field. Resolve both decay products.')
        if (self.rest<1 or abs(self.rest*dp-mass)>1e-10 or min(self.scales)<0 or
                not 0<=locked<=1 or cut<24 or abs(cut-p[-1])>1e-10):
            raise ValueError('Check mass, rates, cutoff and grid')
        self.w=DEG[:,None]*dp*p**2/(2*np.pi**2)
        self.y=np.zeros(6*self.n+3)
        for i,name in enumerate(['light','top']):
            self.y[i*self.n:(i+1)*self.n]=shells(src[name],p,self.w[i])
        self.energy=np.r_[np.tile(p,6),[mass]*3]
        e=src['energy']
        # Return rest-energy differences to the field that generates the mass.
        pool=np.array([e['higgs']+sum(src[z]['E']-src[z]['E0'] for z in ['light','top']),
                       e['gauge'],e['collective']])
        self.y[-3:]=pool*(1-locked)/mass
        self.locked=locked*pool.sum()
        if abs(self.energy@self.y+self.locked-self.E)>1.e-8:
            raise ArithmeticError('Handoff mismatch')

    def call(self,y,jac=0):
        z=np.empty((len(y),len(y))) if jac==1 else np.empty_like(y)
        KERNEL(self.n,self.dp,self.rest,self.scales,np.ascontiguousarray(y),z,jac)
        return z

    def equilibrium(self,T):
        return self.w/(np.exp(self.p/T)-STAT[:,None])

    def measure(self,y):
        z=y[:-3].reshape(6,-1)
        E=z.sum(axis=0)@self.p
        T=brentq(lambda t:self.equilibrium(t).sum(axis=0)@self.p-E,.15,5.)
        ref=self.equilibrium(T)
        d=abs(z-ref)
        delta=(d@self.p).sum()/(2*E)
        return dict(gas=E/self.E,overlap=(1-delta)*E/self.E,DE=delta,
                    DN=d.sum()/(2*ref.sum()),species=max(abs((z-ref)@self.p)/(ref@self.p)),
                    scale=T,particles=z.sum(),reservoir=(y[-3:]*self.energy[-3:]/self.E).tolist())

    def diagnostic(self,y,eta):
        r=self.measure(y)
        return dict(x=float(self.x(eta)),eta=eta,**r)


def solve(name,grid=48,rtol=1e-7,gas_class=Gas,onset=9.,release_budget=False,**kwargs):
    g=gas_class(grid=grid,**kwargs)
    t=np.r_[0.,np.geomspace(1.e-2,g.dt,501)]
    start=0.
    y0=g.y
    pre=None
    if g.scales[-1]>0 and onset>g.x(0.)+1.e-10:
        start=brentq(lambda v:g.x(v)-onset,0,g.dt)
        saved=g.scales[-1]
        g.scales[-1]=0.
        pre=solve_ivp(lambda _,y:g.call(y),(0.,start),g.y,method='BDF',
                      jac=lambda _,y:g.call(y,1),rtol=rtol,atol=rtol*1.e-5,dense_output=True)
        if not pre.success:
            raise ArithmeticError(pre.message)
        y0=pre.y[:,-1]
        g.scales[-1]=saved
        t=np.unique(np.r_[t,start])
    sol=solve_ivp(lambda _,y:g.call(y),(start,g.dt),y0,method='BDF',
                  jac=lambda _,y:g.call(y,1),rtol=rtol,atol=rtol*1.e-5,
                  dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)
    def state(v):
        return pre.sol(v) if v<start else sol.sol(v)
    states=np.column_stack([state(v) for v in t])
    check=np.column_stack([sol.y,states]+([pre.y] if pre else []))
    err=max(abs(g.energy@check+g.locked-g.E))/g.E
    pauli=max((check[:3*g.n]/g.w[:3].reshape(-1,1)).ravel())
    lower=np.min(check[:-3]/g.w.reshape(-1,1))
    if err>3e-7 or pauli>1.00001 or lower<-1e-6 or check.min()<-1e-6:
        raise ArithmeticError((name,err,pauli,check.min()))
    rows=[g.diagnostic(y,s) for y,s in zip(states.T,t)]
    def crossing(kind):
        def gap(row):
            values=[g.minimum-row['gas']]
            if kind:
                values.extend([row['DE']-kind,row['DN']-kind,row['species']-2*kind,
                               g.minimum-row['overlap']])
            return max(values)
        fail=[i for i,r in enumerate(rows) if gap(r)>0]
        if not fail:
            return rows[0]
        i=fail[-1]
        if i==len(rows)-1:
            return None
        v=brentq(lambda v:gap(g.measure(state(v))),t[i],t[i+1])
        return g.diagnostic(state(v),v)

    result=dict(name=name,inputs=g.params,rtol=rtol,E=g.E,minimum=g.minimum,
                initial=rows[0],end=rows[-1],transfer=crossing(0),
                thermal=crossing(.01),strict=crossing(.001),energy_error=err,
                min_number=check.min(),min_f=lower,max_pauli=pauli,nfev=sol.nfev+(pre.nfev if pre else 0),
                njev=sol.njev+(pre.njev if pre else 0))
    if release_budget:
        # The measured charge/current/electric sector after static subtraction.
        # Other reservoirs are disregarded only for this necessary test.
        def surplus(v):
            return state(v)[-1]*g.energy[-1]+g.locked-(1-g.minimum)*g.E
        if surplus(start)>0 and surplus(g.dt)<0:
            when=brentq(surplus,start,g.dt)
            result['release']=g.diagnostic(state(when),when)
        else:
            result['release']=None
    result['extra_if_gas_thermal']=slope.LEFTOVER*(D/g.E+1-rows[-1]['gas'])/rows[-1]['gas']
    if name in ('hard','drift48','late48','contact'):
        track=[]
        for x in [4.,5.,6.,7.,8.,9.,10.,10.5,11.]:
            v=brentq(lambda s:g.x(s)-x,0,g.dt)
            track.append(g.diagnostic(state(v),v))
        result['track']=track
    print(name,sol.nfev,sol.njev,err,pauli,
          [round(result[k]['x'],4) if result[k] else None for k in ('transfer','thermal','strict')],
          'final',rows[-1]['gas'],rows[-1]['DE'],flush=True)
    return result


def cases():
    # W decay and a restricted hard Higgs channel, with no assumed damping
    # of the stored weak current unless explicitly enabled.
    anchor=dict(higgs=0.,weak=0.,current=0.,hard_cut=3.,decay=1.)
    opts={'hard':{},'hard5':dict(hard_cut=5.),'hard8':dict(hard_cut=8.),
          'fine':dict(dp=.25),'short':dict(cut=24.),'tolerance':dict(rtol=3e-7),
          'soft_mode':dict(mass=.5,dp=.25),'fast_mode':dict(mass=2.),
          'hot':dict(gs=.6052,yb=.00719),'cool':dict(gs=.7649,yb=.00961),
          'slow_bath':dict(scatter=.01,split=.01),'weak_contact':dict(weak=1.,decay=0.),
          'no_weak':dict(decay=0.),'no_higgs':dict(hard_cut=0.),
          'no_scatter':dict(scatter=0.,split=0.,decay=0.,hard_cut=0.),
          'only_gas':dict(decay=0.,hard_cut=0.),'line_only':dict(scatter=0.,split=0.,hard_cut=0.),
          'very_slow_split':dict(split=.001)}
    drift=json.loads((HERE/'drift.json').read_text())
    for n in (16,24,48):
        if n!=48:
            opts['early'+str(n)]=dict(grid=n,alternate=True)
        for label,scale in [('late',0.),('drift',.001),('faint',.0001)]:
            opts[label+str(n)]=dict(grid=n,alternate=n==48,drift=scale*drift['mean']['rate'])
    for label,scale,cut in [('below',.000078,3.),('above',.000080,3.),
                            ('tight_held',0.,8.),('tight_faint',.0001,8.),
                            ('tight_early',.0001,8.),('tight_early_fast',.001,8.)]:
        opts[label]=dict(grid=48,alternate='early' not in label,
                         drift=scale*drift['mean']['rate'],hard_cut=cut)
    opts.update(higher_cut_at_late=dict(grid=48,alternate=True,drift=.001*drift['mean']['rate'],hard_cut=8.),
                heavy_drift=dict(grid=48,alternate=True,drift=.001*drift['tight']['rate']))
    contact=dict(contact={},contact_fine=dict(dp=.25,rtol=3e-7),no_current=dict(current=0.),
                 weaker_H=dict(higgs=1e-5),locked10=dict(locked=.10),locked15=dict(locked=.15),
                 no_exchange=dict(scatter=0.))
    return {'channels':{k:dict(anchor,**v) for k,v in opts.items()},'contact':contact}


def job(item):
    return solve(item[0],**item[1])


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=5) as pool:
        for label,options in cases().items():
            data=dict(zip(options,pool.map(job,options.items())))
            (HERE/f'scatter_{label}.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')

"""Weak doublet in the measured 3-D fields. Run with OPENBLAS_NUM_THREADS=1.
This is a probe. The backreaction studies are kinetic.py and yukawa.py.
"""
import ctypes as ct
import json
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.fft import dct
from scipy.special import erf

import lattice
import thermal

HERE = lattice.HERE
PTR, INT, DBL = ct.c_void_p, ct.c_int, ct.c_double
observer = ct.CFUNCTYPE(None, INT, PTR, PTR)
arr = np.ctypeslib.ndpointer(dtype=np.float64, flags='C_CONTIGUOUS')
spinor = np.ctypeslib.ndpointer(dtype=np.complex128, flags='C_CONTIGUOUS')


def build():
    # Read the fields after drift and before the next kick. Never change them.
    src = thermal.C.read_text()
    marker = 'double *o=out+10*t;'
    assert src.count(marker) == 1
    src = ('void (*observe)(int,void*,void*);\n' +
           src.replace(marker, marker+' observe(t,f,u);'))
    flags = ['-O3','-march=native','-fno-math-errno','-fPIC','-shared']
    with tempfile.TemporaryDirectory() as td:
        subprocess.run(['gcc','-std=c11',*flags,'-x','c','-','-lm','-o',td+'/observe.so'],
                       input=src.encode(),check=True)
        subprocess.run(['g++','-std=c++17',*flags,'-fcx-limited-range',str(HERE/'dirac.cpp'),
                        '-o',td+'/spin.so'],check=True)
        fields, lib = (ct.CDLL(td+'/'+s+'.so') for s in ('observe','spin'))
    fields.su2.argtypes = thermal.su2.argtypes
    for name, args in dict(make_grid=[INT,DBL,DBL],drop_grid=[PTR],
            apply=[PTR,arr,arr,spinor,spinor], evolve_grid=[PTR,arr,arr,spinor,DBL],
            sign_grid=[PTR,arr,arr,spinor,spinor,DBL,INT,arr]).items():
        fun = getattr(lib,name)
        fun.argtypes = args
        fun.restype = PTR if name=='make_grid' else None
    return fields,lib


def norm(p):
    return np.sum(abs(p)**2,axis=(0,1))


class Probe:
    def __init__(self,n,L,y,degree):
        assert n%2==0
        self.L, self.dx, self.y, self.degree = L, L/n, y, degree
        self.ptr = lib.make_grid(n,self.dx,y)
        m = 4*degree
        x = np.cos(np.pi*(np.arange(m)+.5)/m)
        self.coeff = dct(erf(degree*x/6.),type=2)[:degree+1]/m
        self.coeff[::2] = 0.

    def project(self,f,u,p,sign):
        z = np.empty_like(p)
        bound = 3/self.dx+self.y*np.linalg.norm(f,axis=-1).max()/np.sqrt(2)
        lib.sign_grid(self.ptr,f,u,p,z,bound,self.degree,self.coeff)
        return .5*(p+sign*z)

    def measure(self,f,u,p):
        z = self.project(f,u,p,SIGN)
        v = np.empty_like(z)
        lib.apply(self.ptr,f,u,z,v)
        # Sum the contributions of the particles and holes for each sample.
        def density(w):
            return (w[::2]+w[1::2])/(4*self.L**3)
        return density(norm(z)), density(SIGN*np.sum((z.conj()*v).real,axis=(0,1)))

    def close(self):
        lib.drop_grid(self.ptr)


SIGN = np.array([1.,-1.,1.,-1.])


def simulate(xi,n=16,L=32/3,y=.5,degree=255,dt=.02,noise=0,frozen=False,end=2.8):
    thermal.use_history(xi)
    _,_,eta,inv = lattice.background()
    steps = int(np.ceil(eta(end)/dt))
    d = float(eta(end)/steps)
    sample = {round(float(eta(x)/d)) for x in (1.4,1.6,2.1,end) if x<=end}
    probe = Probe(n,L,y,degree)
    rng = np.random.default_rng(11307+noise)
    phases = rng.choice([1.,-1.,1j,-1j],size=(n**3,3,2)).repeat(2,axis=2)
    if y==0:
        phases[:,2,:] = 0
    trace, errors, state = [], [], {}
    def field(ptr):
        return np.ctypeslib.as_array(ct.cast(ptr,ct.POINTER(DBL)),shape=(n**3*4,)).reshape(-1,4)
    @observer
    def observe(t,fp,up):
        if errors:
            return
        try:
            f = field(fp)
            u = np.ctypeslib.as_array(ct.cast(up,ct.POINTER(DBL)),shape=(n**3*12,)).reshape(-1,4)
            if t==0:
                state['p'] = probe.project(f,u,phases,-SIGN)
                state['norm'] = norm(state['p'])
                if frozen:
                    state['fixed'] = f.copy(),u.copy()
            if frozen:
                f,u = state['fixed']
            p = state['p']
            # Half at each endpoint, full at interior times. Split a full
            # step at each measurement so that it sees the correct time.
            if t in sample:
                lib.evolve_grid(probe.ptr,f,u,p,.5*d)
                number,energy = probe.measure(f,u,p)
                trace.append(dict(x=float(inv(t*d)),number=number.tolist(),energy=energy.tolist(),
                                  norm_error=float(np.max(abs(norm(p)/state['norm']-1)))))
                if t<steps:
                    lib.evolve_grid(probe.ptr,f,u,p,.5*d)
            else:
                lib.evolve_grid(probe.ptr,f,u,p,d if t else .5*d)
        except Exception as e:
            errors.append(e)
    old = thermal.su2
    try:
        PTR.in_dll(fields,'observe').value = ct.cast(observe,PTR).value
        thermal.su2 = fields.su2
        res = thermal.test(xi=xi,n=n,L=L,dt=dt,threshold=4.,end=end)
        if errors:
            raise errors[0]
        if 'stop' in res or len(trace)!=len(sample):
            raise ArithmeticError(res)
    finally:
        thermal.su2 = old
        probe.close()
    out = dict(xi=xi,n=n,L=L,y=y,degree=degree,dt=dt,noise=noise,frozen=frozen,
               E=res['energy'],error=res['energy_error'],gauss=res['gauss'],trace=trace)
    print(json.dumps(out),flush=True)
    return out


def run(params):
    return simulate(**params)


def setup():
    global fields, lib
    fields, lib = build()


def cases():
    # First, the exact two bosonic histories from weak.json. Then vary
    # spacing at fixed volume, and test the method on the smaller box.
    for xi in (4.5,4.):
        yield dict(xi=xi,n=48,L=32.)
    for n in (24,16,20,32):
        for xi in (4.5,4.):
            yield dict(xi=xi,n=n)
    for options in [dict(noise=1),dict(y=0.),dict(degree=511),dict(dt=.01)]:
        for xi in (4.5,4.):
            yield dict(xi=xi,**options)
    yield dict(xi=4.5,frozen=True)
    yield dict(xi=5.,end=1.6,n=48,L=32.)


def main():
    with ProcessPoolExecutor(max_workers=4,initializer=setup) as pool:
        data = list(pool.map(run,cases()))
    (HERE/'fermions.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')


if __name__=='__main__':
    main()

"""Light W decay pairs, Pauli blocking and homogeneous Yukawa feedback."""
import ctypes as ct
import json
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq
from scipy.special import expit

import lattice
import slope
import thermal

HERE = Path(__file__).resolve().parent


def build(coupled=None):
    # Fail if the shared integrator no longer has the expected hooks.
    src = (HERE/'thermal_su2.c').read_text()

    def replace(start, end, insert):
        nonlocal src
        assert src.count(start) == 1 and src.count(end) == 1
        i = src.index(start)
        j = src.index(end, i)
        src = src[:i]+insert+src[j:]

    replace('    return .5*(1.-fac*fac)', '\n}\n\n#ifdef SCREENING', '''
    return .5*(fac==1.?1.:1.-fac*fac)*kinetic/vol;''')
    replace('#include "screening.h"', '        int n,int steps', '''
#include "kinetic.h"
int kinetic(double y,double states,double dp,double boost,int angles,double *spectrum,double *diagnostics,
''')
    replace('    Gas gas=', '\n#else\nint su2(', '''
    Gas gas={.a=.5*y*y,.c=states/(2.*acos(-1.)*acos(-1.)),.dp=dp,.boost=boost,.angles=angles};
    for(int i=0;i<BINS;i++)gas.weight[i]=gas.c*dp*dp*dp*(i*i+i+1./3.);
    double pressure;
''')
    replace('        daughters=sphere(', '        mass=old_mass;', '''
        daughters=moments(&gas,S,&old_mass,&pressure);
''')
    replace('        if(width && t>0) daughters=deposit(', '\n#else\n        if(width && t>0)', '''
        if(width && t>0)daughters=scatter(&gas,S,g,width,dt,f,v,w,vol,ga,&mass,&pressure,0);
        if(!isfinite(daughters)){stop=-3;goto finish;}
        diagnostics[6*t]=pressure;
        diagnostics[6*t+1]=mass;
        diagnostics[6*t+2]=gas.injected;
        diagnostics[6*t+3]=gas.residual;
        diagnostics[6*t+4]=gas.trial;
        diagnostics[6*t+5]=gas.peak;
''')
    replace('            if(width) deposit(', '            for(int i=0;i<vol;i++)a[i]-=(mass', '''
            if(width && !isfinite(scatter(&gas,S,g,width,dt,f,v,w,vol,ga,&mass,&pressure,1))){
                stop=-3;goto finish;
            }
''')
    replace('finish:', '    free(f);', '''finish:
    memcpy(spectrum,gas.f,sizeof(gas.f));
''')
    if coupled is not None:
        src = coupled(src)
    with TemporaryDirectory() as tmp:
        so = str(Path(tmp)/'kinetic.so')
        subprocess.run(['gcc', '-DSCREENING', '-std=c11', '-O3', '-march=native',
                        '-fno-math-errno', '-I', str(HERE), '-fPIC', '-shared', '-x', 'c',
                        '-', '-lm', '-o', so], input=src, text=True, check=True)
        lib = ct.CDLL(so)
        kernel = lib.kinetic
    kernel.argtypes = [ct.c_double]*4+[ct.c_int]+[lattice.arr]*2+thermal.su2.argtypes
    kernel.restype = ct.c_int
    test = lib.pair_test
    test.argtypes = [lattice.arr,ct.c_int,ct.c_double]
    test.restype = ct.c_double
    return kernel,test


KERNEL,PAIR = build()


def pair_check():
    # The same cell approaches half filling, two different cells conserve
    # the difference in particle numbers, and an overfull pair runs backward.
    for f0 in (0.,.1,.5,.6,.99):
        for same in (0,1):
            for budget in (0.,.01,1.,1.e4):
                a = np.array([f0,f0])
                dR = PAIR(a,same,budget)
                di,dj = (a-f0)*[2.,3.]
                if not (0<=a.min()<=a.max()<=1 and abs(5*di+7*dj-dR)<1e-13 and dR*(.5-f0)>=0):
                    raise ArithmeticError('Pair balance or direction')
                if same and abs(a[0]-(.5+(f0-.5)*np.exp(-budget/5)))>1e-14:
                    raise ArithmeticError('Same-shell solution')
                if not same and abs(di-dj)>1.e-14:
                    raise ArithmeticError('Unequal pairs')
    # A pair in separate shells must relax the sum toward one, even
    # when the two initial occupations differ.
    for initial in ([0.,.9],[.95,.85],[.2,.8]):
        a = np.array(initial)
        old = a.copy()
        dR = PAIR(a,0,3.)
        expected = (old.sum()-1.)*np.exp(-3.*(1/2+1/3)/12)
        if abs(a.sum()-1.-expected)>1.e-14 or abs(dR/12-2*(a[0]-old[0]))>1.e-14:
            raise ArithmeticError('Two-shell solution')


def shape(spectrum,dp,m2,states,R):
    # Compare at equal energy and mass, on this same quadrature.
    p = (np.arange(len(spectrum))+.5)*dp
    weight = states/(2*np.pi**2)*dp*(p*p+dp*dp/12)
    E = np.sqrt(p*p+m2)
    energy = spectrum*weight*E
    if abs(energy.sum()/R-1)>1.e-12:
        raise ArithmeticError('Spectrum fails to reproduce stored energy')
    def fd(T):
        return weight*E*expit(-E/T)
    T = brentq(lambda T:fd(T).sum()-R,1.e-9,p[-1])
    bins = np.array([0,.5,1.,1.5,2.,2.5,3.,4.,5.,np.inf])
    return dict(number=spectrum@weight,
                equal_energy_FD_distance=abs(energy-fd(T)).sum()/(2*R),
                energy_by_p=np.histogram(p,bins=bins,weights=energy)[0].tolist())


def run(xi,n=48,L=32.,dt=.02,dp=.05,boost=1.,angles=64,y=.01,seed=73,end=2.8):
    args = locals().copy()
    if min(dp,dt,angles)<=0 or min(y,boost)<0 or y>=.55/np.sqrt(8):
        raise ValueError('Positive steps and open two-body channel required')
    row = thermal.use_history(xi)
    _,bg,eta,inv = lattice.background()
    l0,b,q0 = lattice.coupling(125.2,171.3)
    g,states = .55,36
    width = 9*g**3/(96*np.pi)
    steps = int(np.ceil(eta(end)/dt))
    t = np.linspace(0,eta(end),steps+1)
    x = inv(t)
    q,A = bg(x).T
    qx,Ax = bg(x,1).T
    curl = 6*xi-1
    scale = np.log(row['H_end_GeV']/(slope.GEV*q0))-x
    table = np.stack([curl*A,q*q,scale,curl*q*Ax,2*q*q*qx,-q],axis=1)
    f,v,w,vac = thermal.initial(n,L,3.6,seed,g,xi)
    log = np.zeros((steps+1,10))
    diag = np.zeros((steps+1,6))
    spectrum = np.zeros(1024)
    stop = KERNEL(y,states,dp,boost,angles,spectrum,diag,n,steps,L/n,t[1],g,width,4.,
                  l0,b,table,f,v,w,log)
    if stop < 0:
        raise ArithmeticError('Nonfinite field, allocation, invalid occupation or momentum overflow')
    if stop:
        log,diag,t,x,q,table = [z[:stop] for z in (log,diag,t,x,q,table)]
    ke,gr,pe,var,hi,power,el,mag,gauss,R = log.T
    pressure,mass,injected,residual,trial,peak = diag.T
    energy = ke+gr+pe+el+mag+R-vac-el[0]
    H = energy+.5*table[:,0]*var
    defect = H-H[0]-cumulative_trapezoid(power,t,initial=0.)
    zero = q0*slope.GEV*np.exp(-np.sqrt(-l0/b))
    mu = np.sqrt(hi*hi+q*q)*np.exp(-x)*row['H_end_GeV']
    out = dict(args,gauss=gauss.max(),deposit_error=residual.max(),peak_f=peak.max(),
               peak_over_zero=mu.max()/zero,max_screen_mass2=mass.max(),
               energy_error=np.max(abs(defect))/np.max(abs(energy)),
               final_R=R[-1],final_injected=injected[-1],final_attempted=trial[-1],
               final_reversible=R[-1]-injected[-1],final_w=pressure[-1]/R[-1])
    if stop:
        out['stop'] = x[-1]
        out['crossing'] = x[np.argmax(mu>=zero)]
    elif end>=2.8:
        late = x>end-.3
        total = energy[late].mean()
        out.update(total=total,fermions=R[late].mean(),fraction=R[late].mean()/total,
                   needed=(1+row['dark']/total)/(1+slope.LIMIT/slope.LEFTOVER))
    # Save binned spectra and times in the convergence and stress tests.
    if n<48 or end<2.8:
        out.update(shape(spectrum,dp,.5*y*y*var[-1],states,R[-1]))
        out['trace'] = [
            dict(x=x[j],R=R[j],total=energy[j],screen_mass2=mass[j],curvature_mass2=table[j,0])
            for j in np.searchsorted(x,[z for z in (1.4,1.55,2.1,2.5) if z<x[-1]])
        ]
    print(args, {k:float(out[k]) for k in ('fraction','stop','energy_error') if k in out},flush=True)
    if (not np.isfinite(log).all() or not np.isfinite(diag).all() or
        out['gauss']>1.e-9 or out['deposit_error']>1.e-11 or out['energy_error']>.01):
        raise ArithmeticError('Conservation failure')
    if not np.allclose(R-3*pressure,mass*var,rtol=1.e-8,atol=1.e-10):
        raise ArithmeticError('Inconsistent matter stress')
    return out


def task(args):
    if 'target' not in args:
        return run(**args)
    from rare import conditioned
    target = args['target']
    with conditioned(target):
        return dict(run(**{k:v for k,v in args.items() if k!='target'}),target=target)


def jobs():
    small = dict(n=24,L=16.)
    return {
        '4':dict(xi=4.),
        '4.5':dict(xi=4.5),
        '4.5 stress':dict(xi=4.5,dt=.01,target=8.,end=2.1),
        '4 stress':dict(xi=4.,dt=.01,target=14.,end=2.1),
        '5 control':dict(xi=5.),
        'small rest':dict(small,xi=4.5,boost=0.),
        'small':dict(small,xi=4.5),
        'small half step':dict(small,xi=4.5,dt=.01),
        'small fine shells':dict(small,xi=4.5,dp=.025,angles=128),
        'small zero Yukawa':dict(small,xi=4.5,y=0.),
        'small larger Yukawa':dict(small,xi=4.5,y=.03),
        'small fast':dict(small,xi=4.5,boost=3.),
    }


def report(runs):
    pair_check()
    for name,args in jobs().items():
        if not all(runs[name][k]==v for k,v in args.items()):
            raise ArithmeticError('Inconsistent input parameters for '+name)
    for name,r in runs.items():
        if 'energy_by_p' in r and abs(sum(r['energy_by_p'])-r['final_R'])>1.e-9:
            raise ArithmeticError('Binned shell energy inconsistent for '+name)
        if 'fraction' in r and abs(r['fraction']*r['total']-r['fermions'])>1.e-9:
            raise ArithmeticError('Energy fraction inconsistent for '+name)
    if abs(runs['small zero Yukawa']['final_reversible'])>1.e-9:
        raise ArithmeticError('Zero Yukawa gas should free stream')
    if runs['small half step']['energy_error']>.6*runs['small']['energy_error']:
        raise ArithmeticError('Time step refinement')
    data = dict(input=dict(mt=171.3,mh=125.2,g=.55,channels=9,states=36,cut=3.6,
                          energy_by_p_lower_edges=[0,.5,1.,1.5,2.,2.5,3.,4.,5.]),
                runs=runs)
    (HERE/'kinetic.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')


if __name__=='__main__':
    pair_check()
    with ProcessPoolExecutor(max_workers=2) as pool:
        report(dict(zip(jobs(),pool.map(task,jobs().values()))))

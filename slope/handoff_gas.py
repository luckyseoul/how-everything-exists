"""Reproduce the plasma runs and recover the spectra and conformal energy ledger."""
import io
import json
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from unittest.mock import patch

import numpy as np

import kinetic
import lattice
import plasma
import thermal

HERE = lattice.HERE
GRIDS = (48,24,16)


def observer(src):
    """Add a read-only measurement at the same integer time as scalar kinetic energy."""
    src = plasma.couple(src)
    marker = 'int kinetic(double response,'
    log = 'double *o=out+10*t;'
    if src.count(marker)!=1 or src.count(log)!=1:
        raise ValueError('Check integrator hooks')
    src = src.replace(marker, '''
static __attribute__((noinline)) void radial(const Q *f,const Q *v,int vol,double *out){
    double mean=0.,speed=0.,ke=0.;
    for(int i=0;i<vol;i++){
        double h=sqrt(norm(f[i]));
        Q p=f[i]*v[i];
        double u=(h>0.)?((p[0]+p[1])+(p[2]+p[3]))/h:0.;
        mean+=h; speed+=u; ke+=u*u;
    }
    out[0]=mean/vol; out[1]=speed/vol; out[2]=.5*ke/vol;
}
int kinetic(double *radial_log,double response,''')
    return src.replace(log,log+'\n        radial(f,v,vol,radial_log+3*t);')


def capture(n, end=None):
    saved = HERE/('plasma.json' if n==48 else 'later_pairs.json')
    ref, = [r for r in json.loads(saved.read_text()) if
            r['xi']==4.5 and r['n']==n and r['seed']==73 and r['response']==1.
            and r['dt']==.02 and r['end']==(2.8 if n==48 else 3.4)]
    kernel = kinetic.build(observer)[0]
    kernel.argtypes = [lattice.arr]+plasma.KERNEL.argtypes
    data = {}
    initial = thermal.initial

    def record_initial(*args):
        state = initial(*args)
        data['vacuum'] = state[-1]
        return state

    def record_kernel(*args):
        if len(args)!=27:
            raise ValueError('Check plasma signature')
        radial = np.empty((args[14]+1,3))
        code = kernel(radial,*args)
        if code:
            raise ArithmeticError('Run stopped, cannot initialize the gas')
        data.update(radial=radial,r=args[3],top=args[5],f=args[11],dt=args[16],
                    log=args[26],table=args[22],dp=args[8],top_dp=args[2])
        return code

    params = {k:ref[k] for k in ('xi','n','L','dt','end','yt','boost','pmax','top_dp','channels','response','seed')}
    if end is not None:
        params['end'] = end
        ref = None
    with patch.object(plasma,'KERNEL',record_kernel), patch.object(thermal,'initial',record_initial), redirect_stdout(io.StringIO()):
        result = plasma.run(**params)
    data.update(ref=ref,run=result)
    return data


def distribution(f,dp,states,mass,weight):
    """Moments use the measure of the solver that generated each population."""
    p = (np.arange(len(f))+.5)*dp
    w = states*dp/(2*np.pi**2)*(p*p+(dp*dp/12 if weight=='shell' else 0.))
    dn = w*f
    omega = np.hypot(p,mass)
    if not (np.isfinite(f).all() and f.min()>=-1.e-12 and f.max()<=1+1.e-10):
        raise ArithmeticError('Unphysical occupation')
    return dict(dp=dp,states=states,mass=mass,weight=weight,p0=.5*dp,f=f.tolist(),number=dn.sum(),
                E=dn@omega,E0=dn@p,pressure=(dn/omega)@(p*p)/3)


def compare(a,b):
    if isinstance(a,dict):
        if a.keys()!=b.keys():
            raise ArithmeticError('Run records have different keys')
        return max(compare(a[k],b[k]) for k in a)
    a,b = np.asarray(a),np.asarray(b)
    if a.shape!=b.shape:
        raise ArithmeticError('Run records have different shapes')
    if a.dtype==object:
        return max(compare(x,y) for x,y in zip(a,b))
    return float(np.max(np.abs(a-b)/np.maximum(1.,np.abs(b))))


def summarize(data):
    ref,run = data['ref'],data['run']
    deviation = compare(run,ref) if ref is not None else None
    if ref is not None and (not np.isfinite(deviation) or deviation>1.e-8):
        raise ArithmeticError(f'Reproduction failed for n={ref["n"]}, difference {deviation}')
    top,log = data['top'],data['log']
    ke,gr,pe,S,hi,power,el,mag,gauss,light = log.T
    heavy,nt,_,_,_,_,E0t,debye,collective,work,variation = top.T
    radius,speed,radial_ke = data['radial'].T
    vacuum = float(data['vacuum'])
    thermal.use_history(run['xi'])
    _,_,eta,inv = lattice.background()
    t = np.linspace(0,eta(run['end']),len(log))
    x = inv(t)
    late = x>run['end']-.3
    if not late.any() or abs(x[-1]-run['end'])>1.e-10:
        raise ArithmeticError('Endpoint or averaging interval missing')
    # Project the final normalized Dirac spin onto the instantaneous eigenspaces.
    dp = float(data['top_dp'])
    mass = run['yt']*np.sqrt(.5*S[-1])
    rx,ry,rz = data['r'].T
    p = (np.arange(len(rx))+.5)*dp
    omega = np.hypot(p,mass)
    hx,hz = p/omega,mass/omega
    z,u = hx*rx+hz*rz,hz*rx-hx*rz
    f = .25*((1+z)**2+u*u+ry*ry)
    top_dist = distribution(f,dp,12,mass,'midpoint')
    light_dist = distribution(data['f'],float(data['dp']),36,.01*np.sqrt(.5*S[-1]),'shell')
    higgs = ke+gr+pe-vacuum
    gauge = el+mag-el[0]
    total = higgs+gauge+collective+light+heavy
    zero = .5*speed*speed
    if min((radial_ke-zero).min(),(ke-radial_ke).min(),(S-radius*radius).min()) < -1.e-10:
        raise ArithmeticError('Radial energy decomposition failed')

    def ledger(op):
        return dict(total=op(total),ke=op(ke),gradient=op(gr),quartic=op(pe),vacuum=vacuum,
                    initial_electric=el[0],electric=op(el),magnetic=op(mag),gauge=op(gauge),
                    collective=op(collective),work=op(work),light=op(light),top=op(heavy),
                    higgs=op(higgs),radial_ke=op(radial_ke),radial_zero_ke=op(zero),
                    rms_field=op(np.sqrt(S)),radius=op(radius),radial_speed=op(speed),
                    curvature_energy=op(.5*data['table'][:,0]*S))

    energy = ledger(lambda a:a[-1])
    mean = ledger(lambda a:a[late].mean())
    checks = [(top_dist['E'],heavy[-1]),(top_dist['E0'],E0t[-1]),(top_dist['number'],nt[-1]),
              (light_dist['E'],light[-1]),(light_dist['number'],run['number']),
              (np.sum(run['energy_by_p']),light[-1])]
    for species,dist in (('light',light_dist),('top',top_dist)):
        # The scalar force from the populations alone fixes their stress trace.
        checks.append((dist['E']-3*dist['pressure'],S[-1]*run['final'][species+'_mass2']))
    for k in ('light','top','total','collective'):
        checks.extend([(energy[k],run['final'][k]),(mean[k],run[k])])
    residual = max(abs(a-b)/max(1.,abs(b)) for a,b in checks)
    if not np.isfinite(residual) or residual>1.e-11:
        raise ArithmeticError(f'Energy or population mismatch {residual}')
    # Count maxima of the mean field radius via sign changes of its derivative.
    times = t[late]
    u = speed[late]
    i = np.flatnonzero((u[:-1]>0.) & (u[1:]<=0.))
    peaks = times[i]+float(data['dt'])*u[i]/(u[i]-u[i+1])
    osc = dict(start_eta=times[0],min_radius=radius[late].min(),max_radius=radius[late].max(),
               std_radius=radius[late].std(),peaks=len(i),max_zero_ke=zero[late].max())
    if len(peaks)>1:
        osc.update(median_peak_spacing=np.median(np.diff(peaks)))
    return dict(n=run['n'],L=run['L'],xi=run['xi'],seed=run['seed'],x=run['end'],eta=t[-1],
                S=S[-1],light=light_dist,top=top_dist,energy=energy,mean=mean,
                mass_gap=light[-1]+heavy[-1]-light_dist['E0']-top_dist['E0'],
                oscillation=osc,source_error=deviation,ledger_error=residual,
                energy_error=run['energy_error'],gauss=run['gauss'],
                current_variation=variation[-1],debye2=debye[-1])


def run(n):
    return summarize(capture(n))


def write(rows):
    if set(rows)!=set(map(str,GRIDS)):
        raise ValueError('Missing grid')
    for row in rows.values():
        for v in (row['mean'],row['energy']):
            total = sum(v[k] for k in ('higgs','gauge','collective','light','top'))
            if abs(v['total']-total)>1.e-10 or row['mass_gap']<0:
                raise ArithmeticError('Energy allocation failed')
    (HERE/'handoff_gas.json').write_text(json.dumps(rows,indent=1,allow_nan=False)+'\n')


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:
        write(dict(zip(map(str,GRIDS),pool.map(run,GRIDS))))

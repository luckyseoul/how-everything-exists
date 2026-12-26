"""Read-only charge and current diagnostics of the SU(2) plasma run."""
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
    src = plasma.couple(src)
    marker = 'int kinetic(double response,'
    log = 'double *o=out+10*t;'
    if src.count(marker)!=1 or src.count(log)!=1:
        raise ValueError('Check integrator hooks')
    src = src.replace(marker, '''
static __attribute__((noinline)) void read_moments(double *out,int vol,double ga,
        const Q *X,const Q *Y,const Q *w){
    double x2=0.,y2=0.,maxx=0.,maxy=0.,dot=0.;
    for(int i=0;i<vol;i++){
        double a=norm(X[i]),b=0.;
        for(int j=3*i;j<3*i+3;j++){
            b+=norm(Y[j]);
            Q r=w[j]*Y[j];
            dot+=(r[0]+r[1])+(r[2]+r[3]);
        }
        x2+=a; y2+=b; maxx=fmax(maxx,a); maxy=fmax(maxy,b);
    }
    out[0]=x2/(2.*ga*vol); out[1]=y2/(2.*ga*vol);
    out[2]=maxx/(2.*ga); out[3]=maxy/(2.*ga); out[4]=dot/(ga*vol);
}
int kinetic(double *obs,double *last,double response,''')
    return src.replace(log,log+'''
        read_moments(obs+5*t,vol,ga,plasma.X,plasma.Y,w);
        if(t==steps){
            size_t count=(size_t)vol*sizeof(Q);
            memcpy(last,plasma.X,count);
            memcpy(last+4*vol,plasma.Y,3*count);
            memcpy(last+16*vol,w,3*count);
            memcpy(last+28*vol,u,3*count);
            memcpy(last+40*vol,f,count);
            memcpy(last+44*vol,v,count);
        }
''')


def capture(n):
    kernel = kinetic.build(observer)[0]
    kernel.argtypes = [lattice.arr,lattice.arr]+plasma.KERNEL.argtypes
    data = {}
    initial = thermal.initial

    def record_initial(*args):
        state = initial(*args)
        data['vacuum'] = state[-1]
        return state

    def record_kernel(*args):
        if len(args)!=27:
            raise ValueError('Check plasma signature')
        obs = np.empty((args[14]+1,5))
        last = np.empty(48*n**3)
        code = kernel(obs,last,*args)
        if code:
            raise ArithmeticError('Run stopped')
        i=0
        for key,d in (('X',1),('Y',3),('w',3),('u',3),('f',1),('v',1)):
            size=4*d*n**3
            data[key]=last[i:i+size].reshape((n,n,n)+(() if d==1 else (3,))+(4,))
            i+=size
        data.update(obs=obs,top=args[5],dt=args[16],log=args[26],table=args[22],
                    dx=args[15],g=args[17],mD2=args[5][-1,7])
        return code

    with patch.object(plasma,'KERNEL',record_kernel), patch.object(thermal,'initial',record_initial), redirect_stdout(io.StringIO()):
        result = plasma.run(xi=4.5,n=n,L=32. if n==48 else 32/3,end=3.4,seed=73)
    data['run'] = result
    return data


def conj(q):
    return q*np.array([1.,-1.,-1.,-1.])


def mul(a,b):
    """Quaternions in the (1,-i sigma) convention of thermal_su2.c."""
    av,bv = a[...,1:],b[...,1:]
    v = a[...,:1]*bv+b[...,:1]*av+np.cross(av,bv)
    return np.concatenate([a[...,:1]*b[...,:1]-(av*bv).sum(-1,keepdims=True),v],axis=-1)


def rotate(u,v):
    return mul(mul(u,v),conj(u))


def transformed(data):
    # Independent, time-independent change of SU(2) basis at each point.
    rng = np.random.default_rng(73)
    a = rng.standard_normal(data['f'].shape)
    a /= np.linalg.norm(a,axis=-1,keepdims=True)
    right = np.stack([conj(np.roll(a,-1,i)) for i in range(3)],axis=-2)
    b = a[...,None,:]
    return dict(data,X=rotate(a,data['X']),Y=rotate(b,data['Y']),w=rotate(b,data['w']),
                u=mul(mul(b,data['u']),right),f=mul(a,data['f']),v=mul(a,data['v']))


def spatial(data):
    """Covariant lattice differences using the live links, with sites periodic."""
    X,Y,w,u,f,v = (data[k] for k in ('X','Y','w','u','f','v'))
    dx = float(data['dx'])
    ga = (.5*float(data['g'])*dx)**2

    def gradient(A):
        return np.stack([(rotate(u[...,j,:],np.roll(A,-1,j))-A)/dx for j in range(3)],axis=-2)

    def divergence(B):
        return sum(B[...,j,:]-np.roll(rotate(conj(u[...,j,:]),B[...,j,:]),1,j)
                   for j in range(3))/dx

    def norm2(A):
        return (A*A).sum(axis=tuple(range(3,A.ndim)))

    dX = gradient(X)
    dY = [gradient(Y[...,i,:]) for i in range(3)]
    curl = np.stack([dY[(j+1)%3][...,j,:]-dY[j][...,(j+1)%3,:] for j in range(3)],axis=-2)
    divY = divergence(Y)
    charge = mul(v,conj(f))
    charge[...,0]=0.
    G = ga*charge+dx*(divergence(w)-np.sqrt(float(data['mD2']))*X)
    ex,ey,el = [norm2(a)/(2*ga) for a in (X,Y,w)]
    kX = np.sqrt(norm2(dX).mean()/norm2(X).mean())
    kY = np.sqrt(sum(norm2(q).mean() for q in dY)/norm2(Y).mean())
    div = np.sqrt(norm2(divY).mean()/norm2(Y).mean())
    rot = np.sqrt(norm2(curl).mean()/norm2(Y).mean())
    # Instantaneous continuum-time exchange powers in the two-moment closure only.
    P = (Y*dX).sum(axis=(-2,-1))/(np.sqrt(3.)*ga)
    Q = (Y*w).sum(axis=(-2,-1))*np.sqrt(float(data['mD2'])/3.)/ga
    return dict(X=ex.mean(),Y=ey.mean(),electric=el.mean(),max_X=ex.max(),max_Y=ey.max(),
                max_electric=el.max(),p99_X=np.quantile(ex,.99),p99_Y=np.quantile(ey,.99),
                k_X=kX,k_Y=kY,k_div=div,k_curl=rot,k_limit=np.sqrt(12.)/dx,
                Y_to_X=P.mean(),electric_to_Y=Q.mean(),gauss=np.sqrt(norm2(G).max()),
                link_norm_error=abs((u*u).sum(axis=-1)-1).max())


def summarize(data):
    import slope
    out = data['run']
    n = out['n']
    if n==48:
        ref = json.loads((HERE/'match_48.json').read_text())
    else:
        ref = json.loads((HERE/'handoff_gas.json').read_text())[str(n)]
    if any(ref[k]!=out[k] for k in ('seed','L','n','xi')) or ref['x']!=out['end']:
        raise ArithmeticError('Mismatched grid')
    row = thermal.use_history(out['xi'])
    _,_,eta,inv = lattice.background()
    t = np.linspace(0,eta(out['end']),len(data['log']))
    x = inv(t)
    X,Y,maxX,maxY,dot = data['obs'].T
    ke,gr,pe,S,_,_,el,mag,_,light = data['log'].T
    heavy,_,_,_,_,_,_,m2,total_xy,work,variation = data['top'].T
    energy = ke+gr+pe+el+mag-el[0]-float(data['vacuum'])+light+heavy+total_xy
    fraction = (1+row['dark']/energy[-1])/(1+slope.LIMIT/slope.LEFTOVER)
    # Compare to both independent scalar sums and the earlier endpoint inventories.
    ledger = dict(ke=ke,gradient=gr,quartic=pe,electric=el,magnetic=mag,light=light,
                  top=heavy,collective=total_xy,work=work,total=energy)
    late = x>out['end']-.3
    errors = [abs(m2[-1]-ref['debye2']),abs(S[-1]-ref['S'])]
    for key,q in ledger.items():
        errors.extend([abs(q[-1]-ref['energy'][key]),abs(q[late].mean()-ref['mean'][key])])
    if n==48:
        for r in ref['series']:
            j = int(np.argmin(abs(x-r['x'])))
            errors.extend([abs(x[j]-r['x']),abs(energy[j]-r['total']),
                           abs(total_xy[j]-r['collective']),abs(heavy[j]+light[j]-r['fermions'])])
    snap = spatial(data)
    other = spatial(transformed(data))
    basis_error = max(abs(snap[k]-other[k])/max(1.,abs(snap[k])) for k in snap)
    power = np.sqrt(m2/3.)*dot
    fields = dict(X=X,Y=Y,electric=el,max_X=maxX,max_Y=maxY,electric_to_Y=power)
    split_error = abs(X+Y-total_xy).max()
    snapshot_error = max(abs(q[-1]-snap[k]) for k,q in fields.items())
    check = dict(ledger=max(errors),split=split_error,snapshot=snapshot_error,
                 gauge_rotation=basis_error,gauss=out['gauss'],link=snap['link_norm_error'])
    if not all(np.isfinite(v) and v<1.e-8 for v in check.values()):
        raise ArithmeticError(f'Failed consistency check at n={n}: {check}')

    def point(j):
        return dict(x=x[j],eta=t[j],total=energy[j],mD2=m2[j],collective=total_xy[j],
                    work=work[j],**{k:q[j] for k,q in fields.items()})

    def window(end):
        take = (x>end-.3)&(x<=end+1.e-12)
        return dict(end=end,total=energy[take].mean(),mD2=m2[take].mean(),
                    collective=total_xy[take].mean(),**{k:q[take].mean() for k,q in fields.items()})

    samples = np.unique(np.searchsorted(x,np.r_[1.,1.4,1.6,1.8,2.,2.2,2.4,2.5,
                                              np.arange(2.6,3.401,.05)]).clip(max=len(x)-1))
    need = max(0.,total_xy[-1]-(1-fraction)*energy[-1])
    return dict(n=n,xi=out['xi'],seed=out['seed'],L=out['L'],dx=float(data['dx']),dt=float(data['dt']),
                final=point(-1),spatial=snap,mean_light_p=ref['light']['E0']/ref['light']['number'],
                needed_heat_fraction=fraction,needed_from_collective=need,needed_Y_if_X_held=need/Y[-1],
                max_heat_if_X_held=1-X[-1]/energy[-1],checks=check,
                windows=[window(s) for s in (2.8,3.1,3.4)],history=[point(j) for j in samples])


def low_k_bounds(data,snap):
    """Spectral upper bounds for the covariant Laplacian, without diagonalizing it."""
    from scipy.sparse import bsr_matrix
    X,Y,u = (data[k] for k in ('X','Y','u'))
    vol = int(np.prod(X.shape[:3]))
    dx = float(data['dx'])
    # B transports the three neighbors in positive directions to this site.
    # The Laplacian is (6 I - B - B.T)/dx^2, with spectrum in [0,12/dx^2].
    q = u.reshape(-1,4)
    s,v = q[:,0],q[:,1:]
    blocks = 2*v[:,:,None]*v[:,None,:]
    for j in range(3):
        k,l = (j+1)%3,(j+2)%3
        blocks[:,j,j] += s*s-(v*v).sum(axis=1)
        blocks[:,k,l] -= 2*s*v[:,j]
        blocks[:,l,k] += 2*s*v[:,j]
    idx = np.arange(vol,dtype=np.int32).reshape(X.shape[:3])
    neighbors = np.stack([np.roll(idx,-1,i) for i in range(3)],axis=-1).ravel()
    offsets = np.arange(vol+1,dtype=np.int32)*3
    B = bsr_matrix((blocks,neighbors,offsets),shape=(3*vol,3*vol))
    back = B.T
    # Four columns: charge, then the three current directions, all in the
    # common local basis. Apply A = I - dx^2 Laplacian/12 repeatedly.
    z = np.concatenate((X[...,None,1:],Y[...,1:]),axis=-2)
    z = np.ascontiguousarray(z.swapaxes(-2,-1).reshape(3*vol,4))

    def dot(a,b):
        r = np.einsum('ij,ij->j',a,b)
        return np.array([r[0],sum(r[1:])])

    initial = dot(z,z)
    cuts = np.array([float(data['mD2']),4*float(data['mD2'])])
    floor = 1.-cuts*dx**2/12.
    if min(floor)<=0:
        raise ValueError('Spectral cut above lattice maximum')
    bounds = [np.ones((2,2))]
    for j in range(1,65):
        y = .5*z+(B@z+back@z)/12.
        if j==1:
            k = np.sqrt(12*(1-dot(z,y)/initial))/dx
            if np.max(abs(k-[snap['k_X'],snap['k_Y']]))>1.e-10:
                raise ArithmeticError('Inconsistent covariant gradients')
        z = y
        # Each unit of squared norm at k^2 <= cut keeps at least this
        # much norm. All modes above the cut contribute nonnegatively.
        bounds.append((dot(z,z)/initial)[None,:]/floor[:,None]**(2*j))
    bounds = np.array(bounds)
    return {key:dict(max_X=np.min(bounds[:,i,0]),max_Y=np.min(bounds[:,i,1]),
                     steps_X=int(np.argmin(bounds[:,i,0])),steps_Y=int(np.argmin(bounds[:,i,1])))
            for i,key in enumerate(('mD','twice_mD'))}


def flat_test():
    """Unit links: a constant plus an alternating pattern with known spectral weights."""
    shape = (4,4,4)
    alt = (-1.)**np.indices(shape).sum(axis=0)
    X = np.zeros(shape+(4,))
    Y = np.zeros(shape+(3,4))
    u = np.zeros_like(Y)
    u[...,0] = 1.
    X[...,1] = 1+2*alt
    Y[...,0,1] = 3+4*alt
    data = dict(u=u,X=X,Y=Y,dx=.5,mD2=1.)
    fractions = np.array([1/5,9/25])
    k = np.sqrt(12*(1-fractions))/.5
    bounds = low_k_bounds(data,dict(k_X=k[0],k_Y=k[1]))
    for cut,key in ((1.,'mD'),(4.,'twice_mD')):
        # The first application removes the entire alternating part.
        expected = fractions/(1-cut*.5**2/12)**2
        measured = [bounds[key]['max_X'],bounds[key]['max_Y']]
        if np.max(abs(measured-expected))>1.e-12:
            raise ArithmeticError('Flat-connection spectral test failed')


def read(n,cache_dir):
    from pathlib import Path
    with np.load(Path(cache_dir)/f'moments{n}.npz',allow_pickle=False) as cache:
        data = dict(cache)
    data['run'] = json.loads(str(data['run']))
    if data['run']['n']!=n:
        raise ArithmeticError('Cache mismatch')
    return data


def run(job):
    n,save_dir,read_dir = job
    data = capture(n) if read_dir is None else read(n,read_dir)
    if save_dir is not None:
        save_dir.mkdir(parents=True,exist_ok=True)
        np.savez(save_dir/f'moments{n}.npz',**dict(data,run=json.dumps(data['run'],allow_nan=False)))
    row = summarize(data)
    row['bounds'] = low_k_bounds(data,row['spatial'])
    if n==16:
        test = low_k_bounds(transformed(data),row['spatial'])
        for key,value in test.items():
            for k,h in value.items():
                if abs(row['bounds'][key][k]-h)>1.e-10:
                    raise ArithmeticError('Gauge covariance of spectral bound failed')
    print(n,row['checks'],row['bounds'],flush=True)
    return row


if __name__=='__main__':
    import argparse
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--cache-dir',type=Path,help='Retain the three snapshots and logs here')
    group.add_argument('--read-cache',type=Path,help='Analyze existing caches instead of rerunning')
    args = parser.parse_args()
    flat_test()
    with ProcessPoolExecutor(max_workers=3) as pool:
        tasks = [(n,args.cache_dir,args.read_cache) for n in GRIDS]
        rows = dict(zip(map(str,GRIDS),pool.map(run,tasks)))
    (HERE/'moment_grid.json').write_text(json.dumps(rows,indent=1,allow_nan=False)+'\n')

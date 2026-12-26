"""Separate the static charge constraint from the mobile electric/current modes."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.sparse import bsr_matrix
from scipy.sparse.linalg import cg,LinearOperator
from scipy.linalg import expm
from moment_grid import read,transformed,mul,conj
from current_limits import ledger
from scatter import HERE,Gas
import lattice
import thermal


def projection(data):
    # Gradient G, links-by-sites, in the adjoint representation.
    dx=float(data['dx'])
    m=np.sqrt(float(data['mD2']))
    ga=(.5*float(data['g'])*dx)**2
    U=data['u'].reshape(-1,4)
    V=len(U)//3
    grid=np.arange(V).reshape(data['f'].shape[:3])
    plus=np.stack([np.roll(grid,-1,axis=i) for i in range(3)],axis=-1)
    t=U[:,1:]
    a=U[:,0]
    I=np.eye(3)
    rot=(2*a*a-1)[:,None,None]*I+2*t[:,:,None]*t[:,None,:]
    rot+=2*a[:,None,None]*np.cross(t[:,None,:],I).swapaxes(-2,-1)
    blocks=np.empty((6*V,3,3))
    blocks[::2]=-I/dx
    blocks[1::2]=rot/dx
    cols=np.empty(6*V,dtype=int)
    cols[::2]=np.arange(3*V)//3
    cols[1::2]=plus.ravel()
    G=bsr_matrix((blocks,cols,np.arange(0,6*V+1,2)),shape=(9*V,3*V))
    adj=G.T
    X,Y,E=(data[k][...,1:].ravel() for k in ('X','Y','w'))
    rho=adj@E+m*X
    external=(ga/dx)*mul(data['v'],conj(data['f']))[...,1:].ravel()
    gauss=max(abs(rho-external))
    # Least energy configuration with this external charge: (G q,m q).
    K=LinearOperator((3*V,3*V),matvec=lambda z:adj@(G@z)+m*m*z,dtype=float)
    q,info=cg(K,rho,rtol=1.e-11,atol=0.)
    if info:
        raise ArithmeticError('Constraint solve failed')
    def energy(z):
        return (z@z)/(2*ga*V)
    E0,X0=G@q,m*q
    S=energy(E0)+energy(X0)
    mobile=energy(E-E0)+energy(X-X0)+energy(Y)
    total=energy(E)+energy(X)+energy(Y)
    err=max(abs(total-S-mobile),abs(S-(q@rho)/(2*ga*V)))
    residual=np.linalg.norm(K@q-rho)/np.linalg.norm(rho)
    if max(err,gauss,residual)>1.e-8:
        raise ArithmeticError((err,gauss,residual))
    return dict(X=energy(X),Y=energy(Y),electric=energy(E),mobile=mobile,static=S,
                static_X=energy(X0),static_E=energy(E0),m=m,gauss=gauss,error=err,residual=residual)


def envelope(omega,nu,t):
    r=nu/(2*omega)
    assert r<1
    return (1+r)/(1-r)*np.exp(-nu*t)


def test():
    # Verify the extremal energy envelope without selecting initial phases.
    for w in (.5,1.3,4.):
        for nu in (.0005,.02,.7):
            L=np.array([[-nu,w],[-w,0.]])
            for phase in np.arange(13)*.5:
                A=expm(L*phase/nu)
                ratio=np.linalg.norm(A,ord=2)**2
                if ratio>envelope(w,nu,phase/nu)+1.e-10:
                    raise ArithmeticError('Energy envelope')


def run(n,cache):
    d=read(n,cache)
    z=projection(d)
    if n==16:
        rotated=projection(transformed(d))
        if max(abs(rotated[k]-v) for k,v in z.items())>1.e-8:
            raise ArithmeticError('Gauge covariance')
    r=ledger(n,3.4)
    g=Gas(grid=n,alternate=n==48)
    assert abs(z['X']+z['Y']-r['energy']['collective'])<1.e-9
    assert abs(z['electric']-r['energy']['electric'])<1.e-9
    S=z['static']
    cap=g.E*(1-g.minimum)
    out=dict(**z,cap=cap,required=1-cap/(z['X']+z['Y']),
             need_if_X_stays=(z['X']+z['Y']-cap)/z['Y'],
             max_visible_if_X_stays=1-z['X']/g.E,max_visible_if_static_stays=1-S/g.E)
    nu=json.loads((HERE/'weak_rate.json').read_text())[str(n)]['eight']
    # q=dx/deta on the field history. Use the same scale as the source.
    history=thermal.use_history(r['xi'])
    q=lattice.background()[1](r['x'])[0]
    unit=history['H_end_GeV']*np.exp(-r['x'])
    out.update(q=q,H_GeV=q*unit,nu_GeV=nu*unit,nu_over_H=nu/q)
    omega=z['m']/np.sqrt(3.)
    if S<cap:
        block=np.log(z['mobile']*envelope(omega,nu,0)/(cap-S))/nu
        out.update(nu=nu,eta_sufficient=block,x_sufficient=g.x(block),
                   static_only_threshold=np.log(z['mobile']/(cap-S))/g.dt)
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--read-cache',type=Path,required=True)
    directory=parser.parse_args().read_cache
    test()
    rows={str(n):run(n,directory) for n in (16,24,48)}
    (HERE/'active_modes.json').write_text(json.dumps(rows,indent=1,allow_nan=False)+'\n')

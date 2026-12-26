"""Continuum wall correction for the saved bubble. Independent low-p diagnostic.

Use equations (4.4), (4.18), (5.2), (5.16) in Garriga et al., astro-ph/9811257.
Time x increases away from the exit pole, so x = -eta_C in the scattering region.
"""
import json

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp, simpson
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal

from bounce import refine
from primordial import HERE, background
import slope


def potential(run,row,start,tol,cap=.005):
    halves = []
    refine(run.S,row['bubble'],start=start,tol=tol,inspect=lambda S,h:halves.extend(h))

    def half(solution):
        t = np.geomspace(solution.t[0],solution.t[-1],12001)
        ph,v,r,j = solution.sol(t)[:4]
        U,G,H = np.array([run.S.U(z) for z in ph]).T
        x = cumulative_simpson(t/r,x=np.log(t),initial=0)
        # W=(ln phi')'=r G/v-2j. Expand W^2-W'-4 using the constraint.
        T = .5*(r*v)**2
        D = r*G/v
        S = T+2*D*(D-4*j)-r*r*(H+2*U)
        # Use the regular series near either pole to avoid cancellation in D-4j.
        S[t<cap] = t[t<cap]**2*(H[0]/3-2*U[0]/9)
        return x,np.array([S,T])

    x,a = half(halves[0])
    y,b = half(halves[1])
    coord = np.r_[x,x[-1]+y[-1]-y[-2::-1]]
    # x ~ ln(t/0.001) in the small cap. The Lorentzian solver starts at 0.001.
    return CubicSpline(coord+np.log(start/.001),np.hstack([a,b[:,-2::-1]]),axis=1)


def reflect(V,p,tol):
    # Outgoing wave at the far pole. Project into incident + reflected at the exit.
    def rhs(x,y):
        f,g = y.reshape(2,2,-1)
        return np.array([g,(V(x)[:,None]-p*p)*f]).ravel()
    amp = np.ones((2,len(p)),complex)
    y0 = np.array([amp,1j*p*amp]).ravel()
    a,b = V.x[0],V.x[-1]
    sol = solve_ivp(rhs,(b,a),y0,method='DOP853',rtol=tol,atol=tol*.001,max_step=.03,t_eval=[a])
    if not sol.success:
        raise ArithmeticError(sol.message)
    f,g = sol.y[:,-1].reshape(2,2,-1)
    incident = .5*(f+g/(1j*p))*np.exp(-1j*p*a)
    reflected = .5*(f-g/(1j*p))*np.exp(1j*p*a)
    rho = reflected/incident
    err = np.max(abs(abs(rho)**2+1/abs(incident)**2-1))
    if err > 2e-6:
        raise ArithmeticError('scattering flux')
    return rho,float(err),1/abs(incident)**2


def transfer(bg,p,shift=0.):
    # Scalar q and tensor w with initial plane waves exp(+ip eta_R).
    # Track the combinations q'+(phi''/phi')q and w'+aH w.
    start,end = bg.x[0]+shift,bg.x[0]+21
    wave = np.exp(1j*p*shift)

    def rhs(N,y):
        q,v,w,h = y.reshape(4,-1)
        u,d,s = bg(N)
        L = 1-u*u-.5*d*d+s
        return np.concatenate([u*v-L*q,L*v+(.5*d*d/u-u*(p*p+4))*q,
                               u*h-w,h-u*(p*p+1)*w])
    y0 = np.array([wave,(2+1j*p)*wave,wave,(1+1j*p)*wave]).ravel()
    sol = solve_ivp(rhs,(start,end),y0,method='DOP853',rtol=2.e-11,atol=1.e-15,max_step=.05,t_eval=[end])
    if not sol.success:
        raise ArithmeticError(sol.message)
    q,v,w,h = sol.y[:,-1].reshape(4,-1)
    u,d,_ = bg(end)
    return -np.array([(.5*d*d*q/u+v)/d,h/(p*p+1)])*np.exp(-end)


def factors(bg,V,p,tol,shift=0.):
    rho,flux,transmitted = reflect(V,p,tol)
    T = transfer(bg,p,shift)
    mix = .5*(abs(1+rho*T.conj()/T)**2+transmitted)
    correction = (2*np.sinh(np.pi*p/2)**2+mix)/np.sinh(np.pi*p)
    return correction,flux,T


def box(V,n):
    x = np.linspace(V.x[0],V.x[-1],n+2)[1:-1]
    d = 1/(x[1]-x[0])**2
    return float(eigh_tridiagonal(V(x)[0]+2*d,np.full(n-1,-d),select='i',
                                  select_range=(0,0),eigvals_only=True)[0])


def wall_table():
    """Apply continuum scattering on the CAMB k grid, retaining its p=0.03 floor.

    For transfer modes with p less than this floor, see primordial_tt.py.
    """
    k,ps,pt = np.loadtxt(HERE/'primordial.dat').T
    info = json.loads((HERE/'primordial.json').read_text())
    p,_,_,ws,wt = np.loadtxt(HERE/'primordial_wall.dat').T
    for m,raw,corrected in ((1.,ps,ws),(3.,pt,wt)):
        nu = np.sqrt(np.maximum(info['p_min']**2,(k*info['radius_Mpc'])**2-m))
        use = nu<=p[-1]
        raw[use] = np.exp(CubicSpline(np.log(p),np.log(corrected))(np.log(nu[use])))
    return k,ps,pt


def main():
    row = json.loads((HERE/'repeat.json').read_text())['5.0']['run']
    run = slope.trajectory(row)
    bg = background(run,.002)
    p = np.geomspace(.00001,10.,361)
    V = potential(run,row,1.e-5,1.e-12)
    V2 = potential(run,row,3.e-5,3.e-13,cap=.009)
    c,flux,T = factors(bg,V,p,1.e-10)
    c2,flux2,_ = factors(bg,V2,p,2.e-11,.5)
    err = np.max(abs(c/c2-1),axis=1)
    # Raw p^3 spectra reassembled independently from the q and w transfers.
    raw = np.array([p*p*abs(T[0])**2/(4*np.pi**2*(p*p+4)),
                    2*p*p*(p*p+1)*abs(T[1])**2/np.pi**2])
    import open_modes
    cross = np.asarray(open_modes.propagate(bg,p,bg.x[0],bg.x[0]+21.,1.e-10))
    mismatch = np.max(abs(raw/cross-1),axis=1)
    print('checks',flux,flux2,err,mismatch,flush=True)
    if max(np.max(mismatch),np.max(err))>2e-4 or not np.all(c>0):
        raise ArithmeticError('mode or correction mismatch')
    x = np.linspace(V.x[0],V.x[-1],12001)
    area = simpson(V(x)[1],x=x)
    report = dict(input=[row['g'],row['M2'],row['bubble']['out']],area=float(area),
                  scalar_box=[box(V,4096),box(V,8192),box(V2,8192)],flux=max(flux,flux2),
                  shifted_start=err.tolist(),raw_check=mismatch.tolist(),
                  peak_p=float(p[c[1].argmax()]),peak_tensor_factor=float(max(c[1])))
    print(report)
    (HERE/'primordial_wall.json').write_text(json.dumps(report,indent=1,allow_nan=False)+'\n')
    np.savetxt(HERE/'primordial_wall.dat',np.c_[p,c.T,(raw*(1+1/p**2)*c).T],fmt='%.12e')


if __name__=='__main__':
    main()

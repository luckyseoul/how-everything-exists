"""Continuum mode spectra for the saved xi=5 Union3 candidate, in CAMB conventions.

Run python3 slope/primordial.py. See primordial.md for the low-p state and checks.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

import slope
import open_modes as om

HERE = Path(__file__).resolve().parent


def background(run, spacing):
    """Extend the open-space background far enough for the highest k to freeze."""
    def ode(N, y):
        V, dV, _ = run.S.U(y[0])
        d = -np.exp(y[1])
        den = 3-.5*d*d
        c = np.exp(-2*N)
        h2 = (run.M2*V+3*c)/den
        return d, -den+c/h2-run.M2*dV/(h2*d)
    a = run.N0
    b = min(run.Ne, a+42.)
    N = np.linspace(a,b,int(np.ceil((b-a)/spacing))+1)
    phi, d = run.y(a)
    sol = solve_ivp(ode,(a,b),[phi,np.log(-d)],method='DOP853',t_eval=N,
                    rtol=1.e-12,atol=1.e-14,max_step=.1)
    om.require(sol.success,sol.message)
    phi, d = sol.y[0],-np.exp(sol.y[1])
    om.require(np.max(abs(run.y(N)[0]-phi)) < 5e-7, 'background mismatch')
    U, dU, _ = np.array([run.S.U(v) for v in phi]).T
    c = np.exp(-2*N)
    h2 = (run.M2*U+3*c)/(3-.5*d*d)
    u = np.sqrt(c/h2)
    s = -(3-.5*d*d-u*u)-run.M2*dU/(h2*d)
    return CubicSpline(N,np.stack([u,d,s],axis=1),extrapolate=False)


def fast(bg,p,depth=80.,duration=15.,tol=2.e-10):
    """Vectorize independent time origins for modes already deep inside the horizon."""
    u = bg(bg.x)[:,0]
    om.require(min(p)>depth and np.all(np.diff(u)<0),'invalid WKB range')
    start = CubicSpline(-np.log(u),bg.x)(np.log(p/depth))
    om.require(max(start)+duration < bg.x[-1],'need longer background')
    K = p*p+4.

    def frequencies(N):
        u,d,s = bg(N).T
        ds = bg(N,1)[:,2]
        e = .5*d*d
        eps = e+u*u
        c = K/(K-e)
        A = 1.+s*c
        dA = c*(ds+s*s*2*e/(K-e))
        return np.sqrt([p*p+3.+2*A-(A*A+(1.-eps)*A+dA)/u**2,
                        p*p+1.-(2.-eps)/u**2])

    u,d,s = bg(start).T
    e = .5*d*d
    A = 1.+s*K/(K-e)
    Z = np.exp(start)*d*np.sqrt(K/(K-e))
    omega = frequencies(start)
    delta = .0001
    dw = (frequencies(start+delta)-frequencies(start-delta))/(2*delta)
    jump = -.5*dw/omega-1j*u*omega
    R,h = 1./(np.array([Z,np.exp(start)])*np.sqrt(2*omega))
    state = np.array([R,(jump[0]-A)*R,h,(jump[1]-1.)*h])

    def rhs(t,state):
        u,d,s = bg(start+t).T
        e = .5*d*d
        eps = e+u*u
        R,Rn,h,hn = state.reshape(4,-1)
        A = 1.+s*K/(K-e)
        return np.concatenate([Rn, -(1.-eps+2*A)*Rn-u*u*(p*p+3.+2*A)*R,
                               hn, -(3.-eps)*hn-u*u*(p*p+1.)*h])

    sol = solve_ivp(rhs,(0,duration),state.ravel(),method='DOP853',rtol=tol,atol=1.e-34,
                    t_eval=[duration],max_step=.1)
    om.require(sol.success, sol.message)
    om.require(max(p*bg(start+duration)[:,0]) < .0002,'late modes not frozen')
    R,_,h,_ = sol.y[:,-1].reshape(4,-1)
    return p**3/(2*np.pi**2)*np.array([abs(R)**2,8*abs(h)**2])


def to_camb(power,p):
    # Scalar power per d ln k. Tensor density and integration measure are different,
    # but conversion gives the same prefactor. Use CAMB's minimal open tensor state.
    return power*(1.+1./p**2)*np.array([np.ones_like(p),np.tanh(np.pi*p/2)])


def spectra(bg, p):
    power = np.empty((2,len(p)))
    lo = p<=120.
    power[:,lo] = om.propagate(bg,p[lo],bg.x[0],bg.x[0]+23.,1.e-10)
    power[:,~lo] = fast(bg,p[~lo])
    return to_camb(power,p)


def table(run,radius,row):
    bg = background(run,.002)
    p0 = .03
    # In CAMB the two spectra share a k grid but take different continuum momenta.
    low = np.geomspace(p0,6.,125)
    k = np.unique(np.r_[np.geomspace(1.e-8,200.,801),.05,
                        np.sqrt(low**2+1)/radius,np.sqrt(low**2+3)/radius,
                        np.sqrt(1-low[low<.8]**2)/radius,np.sqrt(3-low[low<.8]**2)/radius])
    ps,pt = np.sqrt(np.maximum(p0**2,(k*radius)**2-np.array([[1.],[3.]])))
    p,indices = np.unique(np.r_[ps,pt],return_inverse=True)
    both = spectra(bg,p)
    P,T = both[0,indices[:len(k)]],both[1,indices[len(k):]]
    om.require(np.all(np.isfinite(P+T)) and min(P)>0 and min(T)>0,'invalid spectrum')
    # Check cubic interpolation in linear k, the convention for CAMB set_*_table.
    test = CubicSpline(k,[P,T],axis=1)
    om.require(np.min(test(np.geomspace(k[0],k[-1],50001)))>0,'nonpositive spline')
    As,At = test(.05)
    r = At/As
    om.require(abs(As/slope.AS-1)<.0002 and abs(r/row['waves']-1)<.0002,'pivot mismatch')
    return bg,p0,p,k,P,T,test,As,r


def main():
    data = json.loads((HERE/'repeat.json').read_text())['5.0']
    fit,row = data['fit'],data['run']
    run = slope.trajectory(row)
    fut = slope.later(run,fit['h']*slope.H100,fit['wbc'],row['heat'],row['dark'])
    radius = np.exp(fut['today'])/slope.MPC
    om.require(abs(radius*row['h']*np.sqrt(row['curve'])/2997.92458-1)<1.e-8,'curvature scale')
    bg,p0,p,k,P,T,test,As,r = table(run,radius,row)
    print('pivot',As,r,'radius',radius,flush=True)
    np.savetxt(HERE/'primordial.dat',np.c_[k,P,T],fmt='%.12e')

    # Reconstruct old raw p^3 spectra at their six samples, before measure conversion.
    m = data['modes']
    pp = np.array(m['p'])
    norm = slope.AS*np.exp(row['log_residuals'][0])
    old = np.array([np.array(m['scalar_over_power_law'])*norm*(pp/(radius*.05))**(row['tilt']-1.),
                    np.array(m['tensor_over_pivot'])*norm*row['waves']])
    calc = np.array([test(np.sqrt(pp**2+1)/radius)[0],test(np.sqrt(pp**2+3)/radius)[1]])
    old_err = np.max(abs(calc/to_camb(old,pp)-1),axis=1)
    mid = np.array([121.,150.,175.])
    direct = om.propagate(bg,mid,bg.x[0],bg.x[0]+23.,1.e-10)
    join = np.max(abs(fast(bg,mid)/direct-1),axis=1)
    q = np.geomspace(171.,max(p),91)
    varied = fast(background(run,.003),q,depth=145.,duration=16.5,tol=5.e-11)
    change = np.max(abs(varied/fast(bg,q)-1),axis=1)
    om.require(np.max([old_err,join,change]) < .0002,'continuum check')
    report = dict(input=m['input'],radius_Mpc=radius,p_min=p0,points=len(k),As=As,r=r,
                  six_samples=old_err.tolist(),join=join.tolist(),varied=change.tolist())
    (HERE/'primordial.json').write_text(json.dumps(report,indent=1,allow_nan=False)+'\n')
    print(report)


if __name__ == '__main__':
    main()

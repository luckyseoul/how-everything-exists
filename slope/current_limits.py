"""Can the 36 light states carry the current? See current_limits.md."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit

HERE = Path(__file__).resolve().parent
GRIDS = (48,24,16)
G = .55


def ledger(n,x):
    swapped = (n == 48) == (x == 3.4)
    if swapped:
        row = json.loads((HERE/f'match_{n}.json').read_text())
    else:
        row = json.loads((HERE/'handoff_gas.json').read_text())[str(n)]
    if (row['n'], row['x'], row['xi'], row['seed']) != (n,x,4.5,73):
        raise ValueError('Wrong source')
    return row


def gas_check(row):
    """No equilibrium assumption. Use exactly the shells of kinetic.h."""
    l = row['light']
    if l['states'] != 36 or l['weight']!='shell':
        raise ValueError('Different light states')
    dp = l['dp']
    f = np.array(l['f'])
    if min(f)<0 or max(f)>1:
        raise ValueError('Invalid light occupation')
    p = dp*(np.arange(len(f))+.5)
    w = 36/(2*np.pi**2)*dp*(p*p+dp*dp/12)
    n = f*w
    m2 = .5*G**2*sum(n/p)
    energy = n@np.hypot(p,l['mass'])
    if not np.allclose([sum(n),m2,energy],[l['number'],row['debye2'],l['E']],rtol=1.e-11):
        raise ArithmeticError('Light spectrum mismatch')
    q = G/2*sum(n)
    cap = G/2*(w@np.minimum(f,1-f))
    E = row['energy']['collective']
    # RMS shift associated with delta f = -(g/2) f'(p) W in the
    # two retained angular harmonics, relative to the screening-weighted p.
    shift = G*np.sqrt(2*E)/(2*np.sqrt(m2))
    # Compare to the same shell quadrature with zero chemical potential.
    e = np.hypot(p,l['mass'])
    T = brentq(lambda t:(e*w)@expit(-e/t)-energy,.01,10.)
    distance = (e*w)@abs(f-expit(-e/T))/(2*energy)
    k = np.sqrt(m2)
    wD = (n/p)/sum(n/p)
    if not cap <= q+1.e-12 or q*q/(2*m2)>energy/4+1.e-12:
        raise ArithmeticError('Isotropic ceiling')
    return dict(number=sum(n), fd_distance=distance, light_energy=energy, peak_f=max(f),
                mD=k, mean_p=n@p/sum(n), rms_shift_over_mean_p_D=shift/(wD@p),
                mean_p_D=wD@p, mD_over_mean_p_D=k/(wD@p),
                susceptibility_below_mD=sum(wD[p<k]),
                susceptibility_below_3mD=sum(wD[p<3*k]),
                charge_limit_number=q, charge_limit=cap, collective=E,
                energy_limit_number=q*q/(2*m2),energy_limit=cap*cap/(2*m2),
                rms_over_limit=np.sqrt(2*E*m2)/cap)


def norm2(a):
    return (a*a).sum(axis=-1)


def transport(u,v):
    """Adjoint action U^dagger v U, with quaternions as in thermal_su2.c."""
    a,b = u[...,:1], u[...,1:]
    return v+2*np.cross(b,np.cross(b,v)-a*v)


def incoming(u, field):
    result = np.empty_like(field)
    for i in range(3):
        result[...,i,:] = np.roll(transport(u[...,i,:],field[...,i,:]),1,axis=i)
    return result


def covariant_k(u,field,dx):
    """Squared forward differences of site-adjoint fields, summed over directions."""
    diff = 0.
    for i in range(3):
        Ui = u[...,i,:]
        if field.ndim == 5:
            Ui = Ui[...,None,:]
        diff += np.sum((np.roll(field,-1,axis=i)-transport(Ui,field))**2)
    return np.sqrt(diff/np.sum(field*field))/dx


def fourth(a,b):
    # Average |a+sum_i v_i b_i|^4 over directions of the unit velocity.
    aa = norm2(a)
    bb = norm2(b).sum(axis=-1)
    dot = norm2((b*a[...,None,:]).sum(axis=-1))
    sq = norm2(b@b.swapaxes(-1,-2)).sum(axis=-1)
    return aa**2 + (2*aa*bb+4*dot)/3 + (bb**2+2*sq)/15


def energy_witness(rho,J,u,staggered):
    """Lower bound on total fermion energy if even the singlet can vary.

    Pair the measured moments with a test field. If each J is an average
    of adjacent site currents, move that average onto the test field.
    """
    scale = np.maximum(norm2(rho)+3*norm2(J).sum(axis=-1),1.e-30)**(-1/3)
    a = rho*scale[...,None]
    b = 3*J*scale[...,None,None]
    L = np.mean((a*rho).sum(-1)+(b*J).sum((-1,-2)))
    if staggered:
        b = .5*(b+incoming(u,b))
    fourth_mean = np.mean(fourth(a,b))
    # One polarized eigenstate per doublet at each momentum.
    C = .75*(6*np.pi**2/18)**(1/3)
    return C*(2*L/G)**(4/3)/fourth_mean**(1/3)


def number_witness(rho,J):
    """If site currents come from particles of speed <=1, each contributes
    a rank-one matrix with sum of singular values <=g/2. Test five weights.
    """
    lower = np.zeros(rho.shape[:-1])
    for q in (0., .25, .5, .75, 1.):
        M = np.concatenate((np.sqrt(q)*rho[...,None,:],np.sqrt(1-q)*J),axis=-2)
        lower = np.maximum(lower,np.linalg.svd(M,compute_uv=False).sum(-1))
    return 2*lower.mean()/G


def volume_energy(rho,J):
    """Conservative bound requiring separate spatial averages of the
    component norms only. It does not pair sites with particular links.
    """
    I = (norm2(rho)**(2/3)).mean()+3**(2/3)*(norm2(J)**(2/3)).sum(-1).mean()
    C = .75*(6*np.pi**2/18)**(1/3)
    return C*(2/G)**(4/3)*I/9**(1/3)


def local(n, data, gas):
    """Normalize the code fields to physical charge/current, in conformal units."""
    dx = float(data['dx'])
    md = np.sqrt(float(data['mD2']))
    norm = .5*G*dx
    rho = data['X'][...,1:]*md/norm
    J = data['Y'][...,1:]*md/(np.sqrt(3.)*norm)
    u = data['u']
    cap = gas['charge_limit']
    r2 = norm2(rho)
    j2 = norm2(J)
    center = .5*(J+incoming(u,J))
    both = r2+3*j2.sum(axis=-1)
    smooth = r2+3*norm2(center).sum(axis=-1)
    if rho.shape != (n,n,n,3) or J.shape != (n,n,n,3,3):
        raise ArithmeticError('Unexpected grid')
    if not np.allclose([float(data['g']),md,both.mean()/(2*md**2)],
                       [G,gas['mD'],gas['collective']],rtol=1e-8):
        raise ArithmeticError('Mismatched endpoint')
    return dict(energy_X=r2.mean()/(2*md**2),energy_Y=3*j2.sum(-1).mean()/(2*md**2),
                centered_energy=smooth.mean()/(2*md**2),
                bad_sites=(r2>cap**2).mean(),bad_links=(j2>(cap/2)**2).mean(),
                strong_sites=(smooth>cap**2).mean(),
                max_charge_over_limit=np.sqrt(r2.max())/cap,
                max_link_over_limit=2*np.sqrt(j2.max())/cap,
                min_number_outgoing=number_witness(rho,J),
                min_number_center=number_witness(rho,center),
                min_energy_volume=volume_energy(rho,J),
                min_energy_center=energy_witness(rho,center,u,False),
                min_energy_staggered=energy_witness(rho,J,u,True),
                k_charge=covariant_k(u,rho,dx),k_current=covariant_k(u,J,dx),
                k_electric=covariant_k(u,data['w'][...,1:],dx))


def time_checks(data):
    """Use the weaker E_light/4 bound, available on every time slice."""
    import lattice
    import thermal
    thermal.use_history(4.5)
    _,_,eta,inv = lattice.background()
    x = inv(np.linspace(0.,eta(3.4),len(data['log'])))
    L = data['log'][:,9]
    CX,CY,MX,MY,_ = data['obs'].T
    if (np.max(abs((CX+CY)-data['top'][:,8]))>1e-9 or
            abs((len(x)-1)*data['dt']-eta(3.4))>1.e-9):
        raise ArithmeticError('Moment history mismatch')
    # At least one of the three outgoing currents is this large divided
    # by sqrt(3). Each link carries at most half the isotropic charge cap.
    def times(z):
        hit = np.flatnonzero(z>L)
        if not len(hit):
            return dict()
        r = dict(first=x[hit[0]])
        if hit[-1] == len(x)-1:
            r['persistent'] = x[1+np.flatnonzero(z<=L)[-1]]
        return r
    j = np.searchsorted(x,2.8)
    return dict(global_limit=times(4*(CX+CY)), site_limit=times(4*MX),
                one_link_limit=times(16*MY/9),
                early=dict(x=x[j],light=L[j],collective=CX[j]+CY[j],
                           max_site_ratio=np.sqrt(4*MX[j]/L[j]),
                           max_link_at_least=np.sqrt(16*MY[j]/(9*L[j]))))


def analytic_controls():
    """Check the angular average and the saturated isotropic limit."""
    z,w = np.polynomial.legendre.leggauss(4)
    phi = np.arange(8)*np.pi/4
    sini = np.sqrt(1-z*z)[:,None]
    v = np.stack([sini*np.cos(phi),sini*np.sin(phi),z[:,None]+0*phi],axis=-1)
    a = np.array([1.,-2.,3.])
    b = np.arange(9.).reshape(3,3)-2.
    exact = fourth(a,b)
    numerical = .5*w@(norm2(a+v@b)**2).mean(-1)
    if abs(numerical/exact-1)>1.e-12:
        raise ArithmeticError('Angular fourth moment')
    # Polarize one eigenstate of every doublet up to p_F=1.
    rho = np.array([G/2*18/(6*np.pi**2),0.,0.])
    J = np.zeros((3,3))
    E = 18/(8*np.pi**2)
    if (abs(energy_witness(rho,J,None,False)/E-1)>1.e-12
            or abs(number_witness(rho,J)/(18/(6*np.pi**2))-1)>1.e-12):
        raise ArithmeticError('Polarized Fermi sphere')


def adjoint_control(u):
    # The staggered test uses the transpose of link averaging. Check
    # against explicitly averaging a site current to each link.
    rng = np.random.default_rng(42)
    field,b = (rng.normal(size=u.shape[:-1]+(3,)) for _ in range(2))
    avg = np.empty_like(field)
    for j in range(3):
        moved = transport(u[...,j,:]*np.array([1.,-1.,-1.,-1.]),
                          np.roll(field[...,j,:],-1,axis=j))
        avg[...,j,:] = .5*(field[...,j,:]+moved)
    left = (avg*b).sum()
    right = (field*.5*(b+incoming(u,b))).sum()
    if abs(left-right)>1.e-9:
        raise ArithmeticError('Current averaging transpose')


def run(n,cache_dir):
    import moment_grid
    import slope
    data = moment_grid.capture(n) if cache_dir is None else moment_grid.read(n,cache_dir)
    end = ledger(n,3.4)
    if (data['run']['n'],data['run']['L'],data['run']['seed'],data['run']['end']) != (n,end['L'],73,3.4):
        raise ArithmeticError('Different grid or start')
    gas = gas_check(end)
    D = json.loads((HERE/'weak.json').read_text())['settled']['4.5']['run']['dark']
    E = end['energy']['total']
    f_min = (1+D/E)/(1+slope.LIMIT/slope.LEFTOVER)
    comparison = dict(total=E,allowed_remainder=E*(1-f_min),
                      bookkeeping_release=max(0.,gas['collective']-E*(1-f_min)),
                      excess_over_isotropic_limit=gas['collective']-gas['energy_limit'])
    point = local(n,data,gas)
    if abs(gas['fd_distance']-data['run']['equal_energy_FD_distance'])>1.e-9:
        raise ArithmeticError('Unexpected spectrum')
    if n==16:
        adjoint_control(data['u'])
        rotated = local(n,moment_grid.transformed(data),gas)
        if any(abs(point[k]-rotated[k])>1.e-10 for k in point):
            raise ArithmeticError('Gauge invariance failed')
    return dict(early=gas_check(ledger(n,2.8)),late=gas,local=point,history=time_checks(data),
                comparison=comparison)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--read-cache', type=Path, help='Read the caches saved by moment_grid.py')
    args = parser.parse_args()
    analytic_controls()
    result = {str(n):run(n,args.read_cache) for n in GRIDS}
    (HERE/'current_limits.json').write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')

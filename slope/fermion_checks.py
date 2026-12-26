"""Small exact controls on the actual Dirac and induced-current kernels."""
import ctypes as ct
import json
import subprocess
import tempfile
import numpy as np
import fermions as fm
import kinetic
import yukawa


def quaternion(a,b):
    out=np.empty_like(b)
    out[...,0]=a[...,0]*b[...,0]-(a[...,1:]*b[...,1:]).sum(axis=-1)
    out[...,1:]=a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])
    return out


def checks():
    fm.setup()
    lib=fm.lib
    n,L,y=4,4.,.5
    size=3*n**3
    rng=np.random.default_rng(112)
    probe=fm.Probe(n,L,y,255)

    # Full trace on a tiny box after a sudden mass change. Start with
    # zero mass. A constant final mass gives an analytic pair probability.
    f=np.zeros((n**3,4))
    u=np.zeros((n**3,3,4))
    u[...,0]=1.
    changed=f.copy()
    changed[:,0]=np.sqrt(2.)/y
    measured=np.zeros(2)
    for i in range(0,size,2):
        z=np.zeros((n**3,3,4),complex)
        z.reshape(-1,4)[i,:2]=1
        z.reshape(-1,4)[i+1,2:]=1
        p=probe.project(f,u,z,-fm.SIGN)
        measured+=np.sum(probe.measure(changed,u,p),axis=1)
    k=np.sin(2*np.pi*(np.arange(n)+.5)/n)/(L/n)
    p=np.sqrt(np.sum(np.array(np.meshgrid(k,k,k))**2,axis=0))
    omega=np.hypot(1.,p)
    pairs=.5*(1-p/omega)
    exact=np.array([pairs.sum(),(pairs*omega).sum()])/(2*L**3)
    errors={'quench':float(np.max(abs(measured/exact-1)))}

    # Independent dense exponential, gauge covariance, and Hermiticity.
    def unit(shape):
        z=rng.normal(size=shape)
        return z/np.linalg.norm(z,axis=-1,keepdims=True)
    u=unit(u.shape)
    f=rng.normal(size=f.shape)
    G=unit(f.shape)
    neighbor=np.stack([np.roll(G.reshape((n,)*3+(4,)),-1,j).reshape(-1,4) for j in range(3)],axis=1)
    gu=quaternion(G[:,None,:],quaternion(u,neighbor*[1,-1,-1,-1]))
    gf=quaternion(G,f)
    def rotate(z):
        a,b,c,d=G.T[:,:,None]
        A,C=a-1j*d,c-1j*b
        result=z.copy()
        result[:,0]=A*z[:,0]-C.conj()*z[:,1]
        result[:,1]=C*z[:,0]+A.conj()*z[:,1]
        return result
    def apply(f,u,z):
        v=np.empty_like(z)
        lib.apply(probe.ptr,f,u,z,v)
        return v

    H=np.empty((size,size),complex)
    for i in range(0,size,4):
        z=np.zeros((n**3,3,4),complex)
        z.reshape(size,4)[i:i+4]=np.eye(4)
        H[:,i:i+4]=apply(f,u,z).reshape(size,4)
    errors['hermiticity']=np.max(abs(H-H.T.conj()))
    z=rng.normal(size=z.shape)+1j*rng.normal(size=z.shape)
    errors['gauge_H']=np.max(abs(apply(gf,gu,rotate(z))-rotate(apply(f,u,z))))
    v=z.copy()
    w=rotate(v)
    lib.evolve_grid(probe.ptr,f,u,v,.3)
    lib.evolve_grid(probe.ptr,gf,gu,w,.3)
    errors['gauge_step']=np.max(abs(rotate(v)-w))
    errors['gauge_project']=np.max(abs(rotate(probe.project(f,u,v,fm.SIGN))-
                                       probe.project(gf,gu,w,fm.SIGN)))
    eig,Q=np.linalg.eigh(H)
    exact=Q@(np.exp(-.4j*eig)[:,None]*(Q.conj().T@z.reshape(size,4)))
    def split(steps):
        v=z.copy()
        for _ in range(steps):
            lib.evolve_grid(probe.ptr,f,u,v,.4/steps)
        return np.linalg.norm(v.reshape(size,4)-exact)/np.linalg.norm(exact)
    probe_error=[split(i) for i in (10,20,40)]
    probe.close()
    assert errors['quench']<1e-6   # finite polynomial approximation to sign(H)
    assert all(v<1e-11 for k,v in errors.items() if k!='quench')
    assert all(3.9<a/b<4.1 for a,b in zip(probe_error,probe_error[1:]))
    return dict(errors=errors,split=probe_error)


def wave():
    # Longitudinal wave with fixed external charge, no Higgs or magnetic
    # field. For one Fourier mode, time averaging gives Debye screening.
    src=fm.thermal.C.read_text().split('// Optional damping test.')[0]+r'''
#include "current.h"
void test_wave(int steps,double mass,double *out){
    const int n=16;
    Q x[n], y[3*n], u[3*n], w[3*n];
    int p[3*n],m[3*n];
    double pi=acos(-1.),k=2.*sin(pi/n),om=hypot(k,mass)/sqrt(3.),h=2*pi/(steps*om);
    double sum=0.,err=0.,gauss=0.;
    plasma=(Plasma){.X=x,.Y=y,.m=mass};
    memset(x,0,sizeof x);
    memset(y,0,sizeof y);
    for(int j=0;j<3*n;j++){
        int i=j/3;
        u[j]=(Q){1.,0.,0.,0.};
        p[j]=(i+(j%3==0))%n;
        m[j]=(i+n-(j%3==0))%n;
        w[j]=(Q){0.,j%3==0?cos(2*pi*i/n):0.,0.,0.};
    }
    for(int a=0;a<steps;a++){
        double expected=(k*k+mass*mass*cos(om*a*h))/(k*k+mass*mass);
        sum+=w[0][1]/steps;
        err=fmax(err,fabs(expected-w[0][1]));
        for(int i=0;i<n;i++){
            double d=cos(2*pi*i/n)-cos(2*pi*(i-1)/n);
            gauss=fmax(gauss,fabs(w[3*i][1]-w[3*m[3*i]][1]-mass*x[i][1]-d));
        }
        respond(n,u,w,p,m,1.,h);
    }
    out[0]=sum;out[1]=k*k/(k*k+mass*mass);out[2]=err;out[3]=gauss;
}
'''
    with tempfile.TemporaryDirectory() as td:
        so=td+'/test.so'
        subprocess.run(['gcc','-O3','-march=native','-std=c11','-fPIC','-shared',
                        '-x','c','-','-I',str(fm.HERE),'-lm','-o',so],input=src,text=True,check=True)
        wave=ct.CDLL(so).test_wave
        wave.argtypes=[ct.c_int,ct.c_double,fm.arr]
        wave.restype=None
    arr=np.empty((3,4))
    for i,row in enumerate(arr):
        wave(128*2**i,.6,row)
    assert np.max(arr[:,3])<1e-11 and abs(arr[-1,0]-arr[-1,1])<1.e-5
    assert all(3.9<a/b<4.1 for a,b in zip(arr[:,2],arr[1:,2]))
    return dict(mean=arr[:,0].tolist(),static=arr[-1,1],max_error=arr[:,2].tolist(),
                gauss=arr[:,3].max())


if __name__=='__main__':
    kinetic.pair_check()
    data=dict(dirac=checks(),wave=wave(),top=yukawa.mode_checks())
    print(data)
    (fm.HERE/'fermion_checks.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')

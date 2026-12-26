"""Simultaneous light-pair and top production at fixed background.
See fermions.md for assumptions, units and the screening diagnostic.
"""
import ctypes as ct
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.integrate import cumulative_trapezoid

import kinetic
import lattice
import slope
import thermal

HERE = lattice.HERE


def couple(src):
    patches = {
        'static double decay(': '#include "current.h"\nstatic double decay(',
        'kinetic+=norm(a);': """kinetic+=norm(a);
        if(plasma.X){
            // The charge must follow the damped divergence. Include the
            // energy removed from X in what each decay can transfer.
            kinetic+=norm(plasma.X[x])/ga;
            plasma.X[x]*=fac;
        }""",
        'int vol=n*n*n;': """int vol=n*n*n;
    plasma=(Plasma){0};
    if(response>0.){
        plasma.X=allocq(vol);
        plasma.Y=allocq(3*vol);
        if(!plasma.X || !plasma.Y){free(plasma.X);free(plasma.Y);return -1;}
        memset(plasma.X,0,vol*sizeof(Q));
        memset(plasma.Y,0,3*vol*sizeof(Q));
    }""",
        'err=fmax(err,norm(G));': """if(response>0.){
                G-=(dx*plasma.m)*plasma.X[x];
                d[8]+=norm(plasma.X[x]);
                for(int i=0;i<3;i++)d[8]+=norm(plasma.Y[3*x+i]);
            }
            err=fmax(err,norm(G));""",
        'double *o=out+10*t;': """d[8]/=2.*ga*vol;
        d[9]=plasma.work; d[10]=plasma.variation;
        double *o=out+10*t;""",
        'free(f);free(v);': 'free(plasma.X);free(plasma.Y);free(f);free(v);',
        '#include "kinetic.h"': '#include "kinetic.h"\n#include "yukawa.h"',
        'int kinetic(double y,': '''int kinetic(double response,double yt,double top_dp,double *r,int count,double *top_log,
            double y,''',
        'double S=s2/vol, old_mass, mass;': '''double S=s2/vol, old_mass, mass;
        Tops top={.5*yt*yt,top_dp,r,count};
        double *d=top_log+11*t;
        if(t){
            double kick=top_step(top,S,.5*dt,0,d);
            for(int i=0;i<vol;i++)v[i]-=kick*f[i];
        }
        top_step(top,S,0.,t==0,d);''',
        'diagnostics[6*t]=pressure;': '''// Light chiral doublets, T3^2=1/4, massless susceptibility.
        double hard=0.;
        for(int i=0;i<BINS;i++)hard+=gas.f[i]*gas.weight[i]/((i+.5)*gas.dp);
        d[7]=.5*g*g*hard;
        if(response>0.){
            resize_current(vol,ga,response*sqrt(d[7]));
            if(t)respond(vol,u,w,p,m,dx,.5*dt);
        }
        diagnostics[6*t]=pressure;''',
        'a[i]-=(mass-old_mass)*f[i];': """a[i]-=(mass-old_mass)*f[i];
            if(response>0.){
                double h=0.;
                for(int i=0;i<BINS;i++)h+=gas.f[i]*gas.weight[i]/((i+.5)*gas.dp);
                resize_current(vol,ga,response*sqrt(.5*g*g*h));
            }""",
        'if(t<steps){': '''if(t<steps){
            if(response>0.)respond(vol,u,w,p,m,dx,.5*dt);
            double kick=top_step(top,S,.5*dt,0,d);
            for(int i=0;i<vol;i++)v[i]-=kick*f[i];'''}
    for a,b in patches.items():
        if src.count(a)!=1:
            raise ValueError('Check hook '+a)
        src=src.replace(a,b)
    return src


KERNEL = kinetic.build(couple)[0]
KERNEL.argtypes = [ct.c_double]*3+[lattice.arr,ct.c_int,lattice.arr]+KERNEL.argtypes


def run(xi,n=48,L=32.,dt=.02,end=2.8,yt=.5,boost=1.,pmax=24.,top_dp=.02,channels=9.,response=1.,seed=73):
    inp=locals().copy()
    if min(dt,top_dp,L)<=0 or pmax<top_dp or min(yt,response,channels,boost)<0:
        raise ValueError("Check the source and grid settings")
    row = thermal.use_history(xi)
    _,bg,eta,inv=lattice.background()
    l0,b,q0=lattice.coupling(125.2,171.3)
    steps=int(np.ceil(eta(end)/dt))
    t=np.linspace(0,eta(end),steps+1)
    x=inv(t)
    q,A=bg(x).T
    qx,Ax=bg(x,1).T
    scale=np.log(row['H_end_GeV']/(slope.GEV*q0))-x
    curl=6*xi-1
    table=np.stack([curl*A,q*q,scale,curl*q*Ax,2*q*q*qx,-q],axis=1)
    g,y,states=.55,.01,36
    f,v,w,vac=thermal.initial(n,L,3.6,seed,g,xi)
    log,diag,top=[np.zeros((steps+1,k)) for k in (10,6,11)]
    spectrum=np.zeros(1024)
    count=round(pmax/top_dp)
    r=np.empty((count,3))
    stop=KERNEL(response,yt,top_dp,r,count,top, y,states,.05,boost,64,spectrum,diag,n,steps,L/n,t[1],
                g,channels*g**3/(96*np.pi),4.,l0,b,table,f,v,w,log)
    if stop<0:
        raise ArithmeticError('Field or particle failure')
    if stop:
        log,diag,top,t,x,q,table=[z[:stop] for z in (log,diag,top,t,x,q,table)]
    ke,gr,pe,S,hi,power,el,mag,gauss,light=log.T
    pressure,screen,_,residual,_,peak=diag.T
    heavy,_,pop,coh,occ,spin,_,debye,collective,work,variation=top.T
    energy=ke+gr+pe+el+mag+light+heavy+collective-vac-el[0]
    H=energy+.5*table[:,0]*S
    defect=H-H[0]-work-cumulative_trapezoid(power,t,initial=0.)
    zero=q0*slope.GEV*np.exp(-np.sqrt(-l0/b))
    ratio=np.sqrt(hi*hi+q*q)*np.exp(-x)*row['H_end_GeV']/zero

    def point(j):
        return dict(x=x[j],total=energy[j],light=light[j],top=heavy[j],field_over_zero=ratio[j],
                    curvature=table[j,0],light_mass2=screen[j],top_mass2=pop[j],
                    coherence=coh[j],collective=collective[j],debye2=debye[j],W_mass2=g*g*S[j]/4)

    out=dict(inp,current_work=work[-1],current_variation=variation[-1],
             peak_collective=collective.max(),peak_over_zero=ratio.max(),peak_light=peak.max(),peak_top=occ.max(),
             gauss=gauss.max(),spin_error=spin.max(),deposit_error=residual.max(),
             energy_error=np.max(abs(defect))/np.max(abs(energy)),highest=point(np.argmax(ratio)),
             final=point(-1),debye2_max=debye.max())
    if stop:
        out.update(crossing=point(np.argmax(ratio>=1)),stop=x[-1])
    elif end>=2.8:
        if end>2.8:
            windows=[]
            for stop_x in [2.8,3.1,3.4]:
                take=(x>stop_x-.3)&(x<=stop_x+1.e-12)
                if stop_x>end:break
                windows.append(dict(end=stop_x,light=light[take].mean(),top=heavy[take].mean(),
                          total=energy[take].mean(),current=collective[take].mean(),
                          fraction=(light[take]+heavy[take]).mean()/energy[take].mean()))
            out['windows']=windows
        late=x>end-.3
        E=energy[late].mean()
        F=(light+heavy)[late].mean()
        out.update(total=E,light=light[late].mean(),top=heavy[late].mean(),fraction=F/E,
                   needed=(1+row['dark']/E)/(1+slope.LIMIT/slope.LEFTOVER),
                   collective=collective[late].mean(),debye2=debye[late].mean(),W_mass2=g*g*S[late].mean()/4,
                   extra_if_all=slope.LEFTOVER*row['dark']/E)
        if channels and light[-1]>0:
            out.update(kinetic.shape(spectrum,.05,.5*y*y*S[-1],states,light[-1]))
    if (not np.isfinite(log).all() or not np.isfinite(top).all() or
        out['energy_error']>.01 or out['gauss']>1e-9 or out['deposit_error']>1e-11 or
        out['spin_error']>1e-9 or max(peak.max(),occ.max())>1+1e-10):
        raise ArithmeticError(out)
    print(json.dumps(out,allow_nan=False),flush=True)
    return out


def task(args):
    if 'target' in args:
        from rare import conditioned
        args=args.copy()
        target=args.pop('target')
        with conditioned(target):
            return dict(run(**args),target=target)
    return run(**args)


def cases():
    for xi in (4.5,4.):
        yield dict(xi=xi)
    for xi,target in [(4.5,8.),(4.,14.),(5.,None)]:
        yield dict(xi=xi,dt=.01,end=2.1,**({'target':target} if target else {}))
    for xi in (4.5,4.):
        yield dict(xi=xi,response=0.)
    for options in [{},{'response':0.},{'response':2.},{'dt':.01},{'pmax':12.},{'boost':0.},{'boost':3.},{'yt':0.,'response':0.},{'channels':0.}]:
        yield dict(xi=4.5,n=24,L=16.,**options)


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=4) as pool:
        data=list(pool.map(task,cases()))
    (HERE/'plasma.json').write_text(json.dumps(data,allow_nan=False,indent=1)+'\n')

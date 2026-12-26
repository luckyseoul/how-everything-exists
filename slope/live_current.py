"""Add hard weak current relaxation directly to the expanding lattice."""
import io
import json
import ctypes as ct
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from unittest.mock import patch
import numpy as np
from scipy.stats import qmc
import plasma
import kinetic
import lattice

HERE=lattice.HERE


def hook(src):
    src=plasma.couple(src)
    before='        d[7]=.5*g*g*hard;'
    signature='int kinetic(double response,'
    if src.count(before)!=1 or src.count(signature)!=1:
        raise ValueError('Check plasma hooks')
    src=src.replace(signature,'''#include "dissipate.h"
int kinetic(double *record,const double *nodes,int ns,int batches,double partners,double cut,
            double response,''')
    return src.replace(before,'''        double *row=record+7*t;
        if(t && hard>0.){
            double half=(t==steps?.5:1.);
            double nu=partners*projected(&gas,g,g4*S,cut*.5*g*g*hard,ns,
                                        nodes+5*ns*(t%batches));
            double fY=exp(-dt*half*nu),Y2=0.;
            for(int j=0;j<3*vol;j++){
                Y2+=norm(plasma.Y[j]);
                plasma.Y[j]*=fY;
            }
            Y2/=(2.*ga*vol);
            double transfer=Y2*(-expm1(-2.*dt*half*nu));
            row[0]=nu;row[1]=Y2;row[2]=transfer;row[3]=g4*S;
            daughters=heat_current(&gas,S,&mass,&pressure,transfer,row+4);
            if(!isfinite(daughters)){stop=-4;goto finish;}
            hard=0.;
            for(int i=0;i<BINS;i++)hard+=gas.f[i]*gas.weight[i]/((i+.5)*gas.dp);
        }
'''+before)


def run(n,partners=8.,cut=4.,power=12,dt=.02,seed=974,end=3.4,transform=hook,capture=None):
    op=kinetic.build(transform)[0]
    op.argtypes=[lattice.arr,lattice.arr,ct.c_int,ct.c_int,ct.c_double,ct.c_double]+plasma.KERNEL.argtypes
    nodes=np.vstack([qmc.Sobol(5,seed=seed+i).random_base2(power) for i in range(32)])
    nodes[:,4]=np.cos(2*np.pi*nodes[:,4])
    data={}
    def evolve(*args):
        rec=np.zeros((args[14]+1,7))
        code=op(rec,nodes,2**power,32,partners,cut,*args)
        if code:
            raise ArithmeticError((code,rec[:,0].min(),rec[:,2].min(),rec[:,4].max()))
        data.update(record=rec,dt=args[16],log=args[26],top=args[5],spectrum=args[11])
        return code
    with patch.object(plasma,'KERNEL',evolve),redirect_stdout(io.StringIO()):
        r=plasma.run(xi=4.5,n=n,L=32. if n==48 else 32/3,dt=dt,end=end,seed=73)
    if capture is not None:
        capture.update(data)
    rates,Y,heat,_,res=data['record'][:,:5].T
    eta=np.arange(len(rates))*data['dt']
    x=lattice.background()[3](eta)
    out=dict(n=n,partners=partners,cut=cut,power=power,seed=seed,step=dt,
             gauss=r['gauss'],energy_error=r['energy_error'],residual=max(res),peak=r['peak_light'],
             debye2=r['final']['debye2'],max_rate=max(rates),total=r['final']['total'],
             light=r['final']['light'],collective=r['final']['collective'],max_field=r['peak_over_zero'],
             series=[])
    if min(rates)<0 or max(res)>1.e-10:
        raise ArithmeticError('Check rate sign and deposition')
    for stop in (2.,2.4,2.6,2.8,3.,3.2,3.4,3.6,3.8,4.,4.1,4.2,4.3,4.4,4.5,4.6):
        if stop>end:break
        idx=np.flatnonzero(x<=stop+1.e-10)
        i=idx[-1]
        j=idx[x[idx]>stop-.2]
        out['series'].append(dict(x=x[i],eta=eta[i],rate=rates[i],mean_rate=rates[j].mean(),
                                  Y=Y[i],collective=data['top'][i,8],heat=heat[:i+1].sum(),
                                  depth=np.trapezoid(rates[:i+1],eta[:i+1])))
    print(n,partners,cut,power,dt,out['series'][-1],flush=True)
    return out


def main():
    args={'48':(48,), '16':(16,), '24':(24,), 'none':(16,0.), 'tight':(16,8.,9.),
          'pair':(16,1.), 'points':(16,8.,4.,14,.02,541), 'time':(16,8.,4.,12,.01)}
    with ProcessPoolExecutor(max_workers=5) as pool:
        jobs={k:pool.submit(run,*a) for k,a in args.items()}
        out={k:f.result() for k,f in jobs.items()}
    (HERE/'live_current.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')


if __name__=='__main__':
    main()

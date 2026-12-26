"""Pay for changes in the screening scale after each collision and pair update."""
import json
from concurrent.futures import ProcessPoolExecutor
import current_pair
from live_current import HERE


# One current kick changes the screening mass through the heat it deposits.
# At fixed particle counts a transfer of U lowers mD^2 by a fraction alpha U.
# A W decay also changes the screening mass. Offset the change in
# collective energy with the same Gauss-preserving rescaling used in decay.
SETTLE="""
            double prior=plasma.work;
            resize_current(vol,ga,response*sqrt(.5*g*g*SOURCE));
            double change=plasma.work-prior;
            if(change!=0.){
                double K=decay(f,v,w,vol,ga,1.);
                if(!(K>change && K>0.)){stop=-7;goto finish;}
                double fac=sqrt(1.-change/K);
                double removed=fac==1.?0.:decay(f,v,w,vol,ga,fac);
                plasma.work-=removed;
                row[5]+=change;
                row[6]=fmax(row[6],fabs(removed-change));
            }
"""
BEFORE='''
        double gross=0.;
        if(t*dt>START && hard>0.){
            SETTLE_NOW
        }
'''
PAY='''
            if(transfer>0.){
                gross=transfer;
                double X2=0.,cost=0.,weight=0.;
                for(int j=0;j<vol;j++)X2+=norm(plasma.X[j]);
                X2/=2.*ga*vol;
                for(int j=0;j<BINS-1;j++){
                    double hop=gas.f[j]*gas.weight[j]*(1.-gas.f[j+1]);
                    weight+=hop*(gas.energy[j+1]-gas.energy[j]);
                    cost+=hop*(1./(j+.5)-1./(j+1.5))/gas.dp;
                }
                double alpha=cost/(hard*weight);
                double b=1.+alpha*(X2+Y2);
                transfer=2.*gross/(b+sqrt(b*b-4.*alpha*gross));
                if(!(transfer>=0. && transfer<=gross)){stop=-6;goto finish;}
                // Count only external work in the Hamiltonian check.
                // The second resize will add gross-transfer to plasma.work.
                plasma.work-=gross-transfer;
            }
'''


def charge_work(src,start):
    if src.count('if(t && hard>0.)')!=1 or src.count('row[0]=nu;')!=1:
        raise ArithmeticError('Missing collision update')
    resize='resize_current(vol,ga,response*sqrt(.5*g*g*h));'
    if src.count(resize)!=1:
        raise ArithmeticError('Missing outgoing pair update')
    before=BEFORE.replace('SETTLE_NOW',SETTLE.replace('SOURCE','hard')).replace('START',format(start,'.17g'))
    after=('if((t+1)*dt>'+format(start,'.17g')+'){'+SETTLE.replace('SOURCE','h')+'}else '+resize)
    return (src.replace(resize,after).replace('if(t && hard>0.)',before+'if(t && hard>0.)')
            .replace('row[0]=nu;',PAY+'row[0]=nu;').replace('row[3]=g4*S;','row[3]=gross;'))


def run(cut):
    partners=8. if cut else 0.
    r=current_pair.solve(dict(fixed=False,partners=partners,cut=cut or 4.),correction=charge_work)
    r['cost']=r['gross']-r['series'][-1]['heat']
    ok=(0<r['cost']<r['gross']) if partners else (r['cost']==r['gross']==0.)
    if not ok or abs(r['work'])>1.e-7 or r['pair_balance']>1.e-10:
        raise ArithmeticError((r['cost'],r['gross'],r['work']))
    return r


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows=dict(zip(['base','tight','control'],pool.map(run,[4.,9.,None])))
    (HERE/'screening_cost.json').write_text(json.dumps(rows,indent=1,allow_nan=False)+'\n')

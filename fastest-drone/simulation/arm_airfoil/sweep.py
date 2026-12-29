import sys, json; sys.path.insert(0,'.')
from xf import *
from concurrent.futures import ThreadPoolExecutor
V=700/3.6; a=340.3; nu=1.461e-5; M=V/a
fam=['naca0012','naca001264','naca001265','naca001066','naca001234','n63012a','n64012a','n64012','n64015','naca64a010','naca66-018','naca16012','ht12','ht14','sd8020','e297','e168','j5012','s9033','fx71l150','n0011sc','sc20012']
taus=[0.10,0.12,0.14,0.16,0.18,0.20]
T=0.008
jobs=[]
for f in fam:
    for tau in taus:
        jobs.append((f,tau))
def job(j):
    f,tau=j; tag=f"{f}_{int(tau*100)}".replace('-','')
    try: c=coords(f,tau)
    except Exception as e: return dict(f=f,tau=tau,err=str(e))
    xm=c[np.argmax(c[:,1]),0]
    te_ang=None
    r=dict(f=f,tau=tau,xtmax=float(xm))
    al=[0,1,2,4]
    inv=run(c,0,0,[0,2,4],visc=False,tag=tag+'i')
    r['mcr']={k:(mcrit(v['cpmin']) if v['cpmin']<-0.05 else None) for k,v in inv.items()}
    r['cp0']={k:v['cpmin'] for k,v in inv.items()}
    for label,ch in (('c56',0.056),('t8',T/tau)):
        Re=V*ch/nu
        for tr,xtr in (('free',1.0),('trip',0.05)):
            r[f'{label}_{tr}']=dict(Re=Re,ch=ch,pol=run(c,Re,round(M,3),al,xtr=xtr,tag=tag+label+tr))
    return r
with ThreadPoolExecutor(4) as ex: res=list(ex.map(job,jobs))
json.dump(res,open('res.json','w'))
print(len(res), sum('err' in r for r in res))

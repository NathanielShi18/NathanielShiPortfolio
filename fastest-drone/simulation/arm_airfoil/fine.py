import sys, json; sys.path.insert(0,'.')
from xf import *
from concurrent.futures import ThreadPoolExecutor
a=340.3; nu=1.461e-5
import aerosandbox as asb
for n in ['e297','n63012a','n63015a','n64012a','naca001264','naca0012']:
    print(n, 'native t/c %.4f'%asb.Airfoil(n).max_thickness() if n!='naca0012' else '')
fam=['naca0012','naca001264','n63015a','n64012a','e297','fx71l150']
jobs=[(f,tau) for f in fam for tau in (0.12,0.14,0.16)]
T=0.008
def job(j):
    f,tau=j; tag=f"F{f}_{int(tau*100)}"; c=coords(f,tau); ch=T/tau
    o=dict(f=f,tau=tau,ch=ch)
    inv=run(c,0,0,[0,1,1.5,2,3],visc=False,tag=tag+'i')
    o['mcr']={k:mcrit(v['cpmin']) for k,v in inv.items()}
    # usable width where outer thickness >= 7.1mm
    xs=np.linspace(0,1,2001); up=np.interp(xs,c[:len(c)//2+1][::-1,0],c[:len(c)//2+1][::-1,1])
    th=2*up*ch*1000; ok=xs[th>=7.1]; o['w71']=float((ok.max()-ok.min())*ch*1000) if len(ok) else 0
    ok=xs[th>=6.0]; o['w60']=float((ok.max()-ok.min())*ch*1000) if len(ok) else 0
    o['area']=float(np.trapezoid(th,xs)*ch*1000)
    for kmh in (700,750,800):
        V=kmh/3.6; M=round(V/a,3); Re=V*ch/nu
        for lab,xtr,nc in (('n9',1,9),('n5',1,5),('trip',0.05,9)):
            p=run(c,Re,M,[0,1,1.5,2,3],xtr=xtr,ncrit=nc,tag=f"{tag}{kmh}{lab}")
            o[f'{kmh}_{lab}']={k:(v['cl'],v['cd']*ch*1000,v['cpmin'],v['xtr']) for k,v in p.items()}
    return o
with ThreadPoolExecutor(4) as ex: res=list(ex.map(job,jobs))
json.dump(res,open('fine.json','w'))
for o in res:
    print(f"\n{o['f']} tau {o['tau']} chord {o['ch']*1000:.1f}  Mcr a0/1/1.5/2/3: "+' '.join(f"{o['mcr'].get(k,0):.2f}" for k in (0.0,1.0,1.5,2.0,3.0))+f"  width>=7.1mm {o['w71']:.1f}  >=6.0 {o['w60']:.1f} area {o['area']:.0f}mm2")
    for kmh in (700,750,800):
        s=f"  {kmh}: "
        for lab in ('n9','n5','trip'):
            d=o[f'{kmh}_{lab}']
            s+=f"[{lab}] "+' '.join(f"{d[k][1]:.3f}" if k in d else ' nan ' for k in (0.0,1.0,1.5,2.0,3.0))+'  '
        d=o[f'{kmh}_n9']; s+=' cl1.5=%s'%(f"{d[1.5][0]:.3f}" if 1.5 in d else 'nan')+' cpmin1.5=%s'%(f"{d[1.5][2]:.2f}" if 1.5 in d else 'nan')+f" cp*={cpstar(kmh/3.6/a):.2f}"
        print(s)

import sys,time,json; from su2 import *
from multiprocessing import Pool
w=np.radians(2.5);kf=2*np.pi/np.sin(w)
def job(a):
    try: return job_(a)
    except Exception as e: return a[0],'EXC',repr(e)[:300]
def job_(a):
    nm,grp,prm,V,num=a; c='runs/'+nm; res='res/'+nm+'.json'
    if os.path.exists(res): return nm,'cached'
    os.system('rm -rf '+c); rho=1.225; mu=1.79e-5; n=num.get('n',1500)
    if prm=='suboff': g=suboff(); mu=rho*V*4.3561/num['Re']; bl=.12
    else: g=profile(**prm); bl=.3
    G=geom(g[0],g[1]); L=G['L']; y1=num.get('y1',1.1e-6); ni,nj,X,Y=mesh(None,*g,y1,L,L/num.get('hm',80),num.get('dth',.06),gr=num.get('gr',1.15),bl=bl,far=num.get('far',30)); write2d(c,X,Y); Re=rho*V*L/mu
    cfg(c,V,Re,L,n=n,lm=num.get('lm',False),Tu=num.get('Tu',.002),mutr=num.get('mutr',2.),cfl=num.get('cfl',5),cflmax=num.get('cflmax',1000),sub=num.get('sub',{})); t=time.time(); r=run(c)
    if r: return nm,'FAILED',open(c+'/log').read()[-300:]
    q=.5*rho*V*V; h,H=hist(c); cd=H[:,h.index('CD')]; hs,S_=surf(c); S_=S_[np.argsort(S_[:,0])]; x,y=S_[:,hs.index('x')],S_[:,hs.index('y')]; cp=S_[:,hs.index('Pressure_Coefficient')]; cf=S_[:,hs.index('Skin_Friction_Coefficient_x')]
    m=lambda a:(a[1:]+a[:-1])/2; ds=np.hypot(np.diff(x),np.diff(y)); Af=(2*np.pi*m(y)*m(cf)*ds).sum(); Ap=(2*np.pi*m(y)*m(cp)*np.diff(y)).sum(); A=cd[-1]; Dp,Df=(A-Af)*q,Af*q
    np.savez('res/%s.npz'%nm,x=x,r=y,cp=cp,cf=cf,yp=S_[:,hs.index('Y_Plus')],prof=np.c_[g[0],g[1]])
    o=dict(name=nm,grp=grp,prm=prm,V=V,num=num,**{k:float(v) for k,v in G.items()},Re=Re,cells=ni*nj,drag=A*q,Dp=Dp,Df=Df,CdA=A,Cd=A/(np.pi*G['D']**2/4),Cwet=A/G['Swet'],ypmax=float(S_[:,hs.index('Y_Plus')].max()),drift=float(np.ptp(cd[-100:])/A),its=len(cd),res=float(H[-1,h.index('rms[Rho]')]))
    json.dump(o,open(res,'w'))
    return nm,'%.2fN p%.2f(int %.2f) f%.2f CdA %.4gcm2 Cd %.4f Cwet %.5f osc %.3f%% res %.1f y+%.2f its %d %ds'%(A*q,Dp,Ap*q,Df,A*1e4,o['Cd'],o['Cwet'],o['drift']*100,o['res'],o['ypmax'],len(cd),time.time()-t)
jobs=[]; mm=1e-3; V7=194.444
def B(D,no,par,ta,**k): L=no+par+ta; return dict(dict(kind='std',L=L*mm,D=D*mm,nose=no/L,tail=ta/L),**k)
S=lambda L,D,**k:dict(dict(kind='std',L=L*mm,D=D*mm,nose=.3,tail=.45),**k)
add=lambda nm,grp,prm,V=V7,**num: jobs.append((nm,grp,prm,V,num))
add('base67x510','key',B(67,50,380,80)); add('base65x430','key',B(65,50,300,80)); add('base65x485','key',B(65,50,355,80))
for ta in(50,65,100,120,160,200,260): add('tail_%d'%ta,'tail',B(67,50,380,ta))
for no in(15,33.5,80,110,150): add('nose_%d'%no,'nose',B(67,no,380,120))
for par in(280,330,430,480): add('len_%d'%par,'len',B(67,50,par,120))
for D in(62,65,70,75): add('dia_%d'%D,'dia',B(D,50,380,120))
for D in(60,67,75,90):
    for L in(300,400,430,510,600,700): add('s_%d_%d'%(L,D),'size',S(L,D))
F=lambda kind,**k:dict(dict(kind=kind,L=.51,D=.067),**k)
add('f_ellipsoid','form',F('ellipsoid')); add('f_teardrop','form',F('std',nose=.25,tail=.75)); add('f_aftfull','form',F('std',nose=.55,tail=.45)); add('f_bullet','form',F('bullet',nose=.25)); add('f_hemicyl','form',F('hemicyl')); add('f_blunt','form',F('cylinder',rho=.004))
add('f_trunc','form',B(67,50,380,120,base=.45)); add('f_tail15','form',B(67,50,380,120,ntail=1.5)); add('f_tail3','form',B(67,50,380,120,ntail=3.))
for v in(500,600,650,750,800): add('v_%d'%v,'speed',B(67,50,380,120),v/3.6)
add('g_fine','grid',B(67,50,380,120),hm=120,gr=1.1,dth=.045); add('g_coarse','grid',B(67,50,380,120),hm=55,gr=1.22,dth=.08)
add('q12','val','suboff',68,Re=1.23e7,y1=4e-6); add('q25','val','suboff',68,Re=2.46e7,y1=2.3e-6)
# motor pods: 38 mm dia, 42 mm straight motor section, printed nose in front, spinner behind
for no in(4,19,30,45,60,80): add('podn_%d'%no,'podnose',B(38,no,42,35) if no>4 else dict(kind='std',L=.081,D=.038,nose=.004/.081,tail=35/81,rho=.0015))
for ta in(3,20,50,70): add('podt_%d'%ta,'podtail',B(38,45,42,ta) if ta>3 else dict(kind='std',L=.09,D=.038,nose=.5,tail=3/90,rho=.0015))
for D in(35,41): add('podd_%d'%D,'poddia',B(D,45,42,35))
add('td_inline_90_240_180','tear',B(67,90,240,180)); add('td_inline_70_240_160','tear',B(67,70,240,160)); add('td_inline_110_240_230','tear',B(67,110,240,230))
add('td_side_80_120_200','tear',B(87,80,120,200)); add('td_side_100_120_230','tear',B(87,100,120,230)); add('td_side_60_120_150','tear',B(87,60,120,150))
add('tube_ref_50_380_120','tear',B(67,50,380,120))
for no in(50,60,70,80):
    for ta in(120,140,160):
        if (no,ta)!=(70,160): add('tdr_%d_240_%d'%(no,ta),'tear2',B(67,no,240,ta))
add('tdr_fit_60_240_200','tear2',B(67,60,240,200)); add('tdr_fit_70_240_200','tear2',B(67,70,240,200)); add('tdr_fit_60_240_160_n3','tear2',B(67,60,240,160,ntail=3.)); add('tdr_fit_60_240_180_n25','tear2',B(67,60,240,180,ntail=2.5)); add('tdr_fit_60_300_120','tear2',B(67,60,300,120)); add('tdr_fit_60_300_140','tear2',B(67,60,300,140)); add('tdr_fit_50_240_180_n25','tear2',B(67,50,240,180,ntail=2.5))
if __name__=='__main__':
    os.makedirs('res',exist_ok=True); sel=sys.argv[2:] 
    J=[j for j in jobs if not sel or any(j[0].startswith(s) for s in sel)]
    with Pool(int(sys.argv[1])) as p:
        for x in p.imap_unordered(job,J): print(*x,flush=True)

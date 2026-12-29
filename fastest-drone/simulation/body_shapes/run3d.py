from body3d import *; import time,sys,json
os.makedirs('res3',exist_ok=True); L=.55; V=194.444; q=.5*1.225*V*V; mm=1e-3
k=lambda v:(lambda x:0*x+v)
def fade(v): return lambda x: v*(1-(lambda t:t*t*(3-2*t))(np.clip((x/L-.30)/.35,0,1)))
fitD=2*np.sqrt(40.5*24.5)
# name: equal-area diameter mm, a1, a3, aoa
def ov(w,h): return (np.sqrt(w*h),k((w-h)/(w+h)),k(0),0)
TD=((70,240,160),)
C={'sqtd1_a5':(53.48,k(.22),k(-.14),5,(70,240,160)),'td_inline_round_a5':(67,k(0),k(0),5,(70,240,160)),'sq_mid':(61.8,k(.22),k(-.14),0,(300,0,250)),'sq_mid_lm':(61.8,k(.22),k(-.14),0,(300,0,250)),'round_mid':(73,k(0),k(0),0,(320,0,260)),'sqtd1_long':(53.48,k(.22),k(-.14),0,(70,300,160)),'sqtd1_full':(53.48,k(.22),k(-.14),0,(70,280,200)),'sqtd_wire':(56.2,k(.17),k(-.13),0,(70,280,160)),'sq1':(53.48,k(0.22),k(-0.14),0),'sqtd1':(53.48,k(0.22),k(-0.14),0,(70,240,160)),'sq2':(56.94,k(0.23),k(-0.09),0),'sqtd2':(56.94,k(0.23),k(-0.09),0,(70,240,160)),'sq3':(59.76,k(0.24),k(-0.05),0),'sqtd3':(59.76,k(0.24),k(-0.05),0,(70,240,160)),'otd_115':ov(70.2,61.0)+TD,'otd_125':ov(72.1,57.7)+TD,'otd_140':ov(75.1,53.7)+TD,'fit70x61':ov(70.2,61.0),'fit75x54':ov(75.1,53.7),'otd_inline':ov(81,49)+((70,240,160),),'td_inline_round':(67,k(0),k(0),0,(70,240,160)),'otd_flat':ov(153,44)+((60,120,150),),'otd_stack':ov(76,88)+((60,120,150),),'td_side_round':(87,k(0),k(0),0,(60,120,150)),'otd_flat_long':ov(153,44)+((80,120,230),),
 'ellchine':(67,k(.3913),k(0),0),'ellchine_a5':(67,k(.3913),k(0),5),'fit72x57':ov(72.4,56.8),'fit92x45':ov(92,44.5),'fit104x42':ov(104,42),'round':(67,k(0),k(0),0),'ell15':(67,k(.2),k(0),0),'ell2':(67,k(1/3),k(0),0),'ell3':(67,k(.5),k(0),0),'fit81x49':(fitD,k(32/130),k(0),0),'chine':(67,k(.45),k(.15),0),'sr71nose':(67,fade(.45),fade(.15),0),
 'round_a5':(67,k(0),k(0),5),'fit81x49_a5':(fitD,k(32/130),k(0),5),'chine_a5':(67,k(.45),k(.15),5),'sr71nose_a5':(67,fade(.45),fade(.15),5)}
def tdo(n):
    """tdo_L550_D76_x30_r165 : oval teardrop, no straight part. L mm, equal-area diameter mm, thickest point % from nose, width/height x100"""
    p={t[0]:float(t[1:]) for t in n.split('_')[1:] if len(t)>1}; r=p['r']/100; no=p['L']*p['x']/100
    return (p['D'],k((r-1)/(r+1)),k(0),0,(no,0,p['L']-no))
def one(n):
    if os.path.exists('res3/%s.json'%n): return n,'cached'
    if n.startswith('tdo_'): C[n]=tdo(n)
    D,a1,a3,al=C[n][:4]; no,pa,ta=C[n][4] if len(C[n])>4 else (50,380,120); L=(no+pa+ta)*mm; g=profile('std',L,D*mm,nose=no/(no+pa+ta),tail=ta/(no+pa+ta)); fine=n.endswith('_f'); ni,nj,X,Y=(mesh(None,*g,1.1e-6,L,L/80,.06,gr=1.15) if fine else mesh(None,*g,1.2e-6,L,L/60,.08,gr=1.2)); half=al!=0; nk=32 if (half or fine) else 16
    c='runs3/'+n; P,I=write3d(c,X,Y,a1,a3,nk,half); Sw,Af,S=bodygeom(P,I,not half); np.save('res3/%s_surf.npy'%n,S)
    cfg(c,V,1.225*V*L/1.79e-5,L,n=380,axi=False,sym='symz' if half else 'symy, symz',aoa=0,lm=(n.endswith('_lm')),sub={'SIDESLIP_ANGLE':al,'CONV_CAUCHY_ELEMS':60,'CONV_CAUCHY_EPS':'2E-7','CONV_STARTITER':200}); t=time.time(); r=run(c,1)
    if r: return n,'FAILED',open(c+'/log').read()[-300:]
    h,H=hist(c); m=2 if half else 4; cd=H[:,h.index('CD')]*m; cl=H[:,h.index('CFy')]*m if half else 0*cd
    o=dict(name=n,aoa=al,L=L,nose=no,par=pa,tail=ta,eqD=D,CdA=cd[-1],ClA=cl[-1],Swet=Sw,Afront=Af,width=2*S[...,2].max(),height=2*S[...,1].max(),drift=float(np.ptp(cd[-50:])/cd[-1]),its=len(cd),cells=ni*nj*nk); o={a:(float(b) if not isinstance(b,(str,int)) else b) for a,b in o.items()}
    json.dump(o,open('res3/%s.json'%n,'w')); return (n,'CdA %.3fcm2 drag %.2fN ClA %.2fcm2 lift %.1fN wet %.0fcm2 front %.1fcm2 %.0fx%.0fmm drift %.2f%% its %d %.0fs'%(cd[-1]*1e4,cd[-1]*q,cl[-1]*1e4,cl[-1]*q,Sw*1e4,Af*1e4,o['width']*1e3,o['height']*1e3,o['drift']*100,len(cd),time.time()-t))

if __name__=='__main__':
    from multiprocessing import Pool
    with Pool(int(sys.argv[1])) as p:
        for x in p.imap_unordered(one,sys.argv[2:]): print(*x,flush=True)

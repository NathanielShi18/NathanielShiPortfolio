"""Parametric copy of the current drone (model revision 20: 98 x 490 teardrop, arms 15 deg forward, pod v4) for small-step drag studies.
Three overlapping closed solids per quarter (body, pod, arm), no fillet (the fillet study found 0.5-2 mm fillets tie). CAD frame: mm, +Z flight, nose tip Z 420, tail tip Z -70.
python3 param.py <case> [more cases]   -> runs rho.py (compressible) on the standard mesh; LEV=1 for the fine mesh."""
import numpy as np,os,sys,subprocess,json,cadstl,drone
HERE=os.path.dirname(os.path.abspath(__file__))
BASE=dict(width=98.,length=490.,xwide=None,     # body: max diameter, length, widest point as distance from the nose (None = as CAD, 140)
          sweep=15.,armz=0.,chord=60.,thick=9.15,  # arm: forward sweep deg, shift along body (+ = toward nose), chord, thickness
          rpod=124.7,podz=0.,pnose=1.,ptail=1.,flat=None,znose=420.)   # pod: motor radius, shift (follows armz automatically), nose and tail length factors
def body_outline():
    f=HERE+'/body_outline.npy'
    if not os.path.exists(f):
        T=cadstl.load(os.environ['CADSTL']); P=T.reshape(-1,3); r=np.hypot(P[:,0],P[:,1]); th=np.degrees(np.arctan2(abs(P[:,1]),abs(P[:,0]))); m=abs(th-45)>32; P=P[m]; r=r[m]
        zs=np.r_[np.linspace(-70,-60,6),np.arange(-58,400,2.),np.linspace(400,420,41)]; rb=np.array([r[abs(P[:,2]-z)<(.6 if z>398 else 1.2)].max() if (abs(P[:,2]-z)<(.6 if z>398 else 1.2)).any() else np.nan for z in zs]); k=~np.isnan(rb); zs,rb=zs[k],rb[k]; w=np.where(zs>398,.6,1.2); zc=np.where(zs<280,zs+w,zs-w)   # the windowed maximum belongs to the window edge nearer the widest point
        zc=np.r_[-70.,zc,420.]; rb=np.r_[rb[0],rb,0.]; o=np.argsort(zc); np.save(f,np.c_[zc[o],rb[o]])
    return np.load(f)
def body(p):
    B=body_outline(); x=420-B[:,0]; r=B[:,1]; o=np.argsort(x); x,r=x[o],r[o]; xw0=x[r.argmax()]; L0=490.
    xw=p['xwide'] or xw0*p['length']/L0; L=p['length']
    xn=np.where(x<=xw0,x*xw/xw0,xw+(x-xw0)*(L-xw)/(L0-xw0)); r=r*p['width']/(2*r.max())
    if p.get('flat'): x1,x2=p['flat']; xn=np.where(x<=xw0,x*x1/xw0,x2+(x-xw0)*(L-x2)/(L0-xw0))   # constant section from x1 to x2 behind the nose tip
    Z=p.get('znose',420.)-xn; return Z,r      # nose tip stays at Z 420; the tail moves when the length changes
def revolve(Z,r,c,nphi):
    o=np.argsort(Z); Z,r=Z[o],r[o].copy(); Z=np.r_[Z[0]-1e-3,Z,Z[-1]+1e-3]; r=np.r_[0,r,0]; ph=np.linspace(0,2*np.pi,nphi+1)
    return drone.tri_grid(np.stack([c[0]+r[:,None]*np.cos(ph),c[1]+r[:,None]*np.sin(ph),np.repeat(Z[:,None],nphi+1,1)],-1))
def pod(p,dz):
    a=np.loadtxt(HERE+'/pod_outline.csv',delimiter=',',comments='#'); x,r=a.T; xm0,xm1=45.,100.   # motor cylinder stays; nose and tail stretch
    xn=np.where(x<xm0,xm0-(xm0-x)*p['pnose'],np.where(x>xm1,xm1+(x-xm1)*p['ptail'],x)); Z=86.9-xn+dz; c=p['rpod']/2**.5; return revolve(Z,r,(c,c),96)
def arm(p,dz,tailz):
    A=np.loadtxt(HERE+'/../arm_airfoil/naca64a014_arm.dat',skiprows=1); xs=A[:,0]*p['chord']; ys=A[:,1]/A[:,1].max()*p['thick']/2
    er=np.array([1,1,0])/2**.5; en=np.array([-1,1,0])/2**.5; ez=np.array([0,0,1.]); s=np.linspace(4,p['rpod'],40)
    # CAD: trailing edge at Z 7.8 at 90 mm from the axis with 15 deg forward sweep and a 60 mm chord. Sweep pivots about the pod end; a longer chord grows forward.
    te=7.8+(p['rpod']-90)*np.tan(np.radians(15))-(p['rpod']-s)*np.tan(np.radians(p['sweep']))+dz
    S=s[:,None,None]*er+((te[:,None]+p['chord']-xs[None,:])[...,None]*ez)+(ys[None,:,None]*en); T=drone.tri_grid(S)
    for e in(0,-1):
        q=S[e]; m=q.mean(0); T=np.r_[T,np.stack([np.broadcast_to(m,q[1:].shape),q[1:],q[:-1]],1)]
    return T
def build(name,**kw):
    p=dict(BASE,**kw); dz=p['armz']; Zb,rb=body(p); P=dict(body=revolve(Zb,rb,(0,0),180),pod=pod(p,dz+p['podz']),arm=arm(p,dz,Zb.min())); zmax=p['znose']; f='runsd/%s.stl'%name; os.makedirs('runsd',exist_ok=True)
    with open(f,'w') as o:
        for k in('body','pod','arm'):
            t=P[k]; Q=np.stack([(zmax-t[...,2])*1e-3,t[...,0]*1e-3,t[...,1]*1e-3],-1)[:,::-1]; Q=Q[(Q[...,1].max(1)>-.004)&(Q[...,2].max(1)>-.004)]; N=np.cross(Q[:,1]-Q[:,0],Q[:,2]-Q[:,0]); N/=np.maximum(np.linalg.norm(N,axis=1),1e-30)[:,None]
            o.write('solid %s\n'%k+''.join('facet normal %g %g %g\nouter loop\nvertex %.8g %.8g %.8g\nvertex %.8g %.8g %.8g\nvertex %.8g %.8g %.8g\nendloop\nendfacet\n'%(tuple(a)+tuple(q.ravel())) for q,a in zip(Q,N))+'endsolid %s\n'%k)
    json.dump(p,open('resd/par_%s.params.json'%name,'w')); return f,p
CASES={'p0':{},'w89_c72_pt12':dict(width=89.,chord=72.,ptail=1.2),'p0w':{},
 'w92':dict(width=92.),'w89':dict(width=89.),'w95':dict(width=95.),'w104':dict(width=104.),'L460':dict(length=460.),'L520':dict(length=520.),'xw110':dict(xwide=110.),'xw180':dict(xwide=180.),'xw220':dict(xwide=220.),
 'sw5':dict(sweep=5.),'sw10':dict(sweep=10.),'sw20':dict(sweep=20.),'sw25':dict(sweep=25.),'az-20':dict(armz=-20.),'az20':dict(armz=20.),'az40':dict(armz=40.),
 'c50':dict(chord=50.),'c72':dict(chord=72.),'c85':dict(chord=85.),'t8':dict(thick=8.),'pt12':dict(ptail=1.2),'pt08':dict(ptail=.8),'pn08':dict(pnose=.8),'pn12':dict(pnose=1.2),'rp115':dict(rpod=114.8),'w89f':dict(width=89.,flat=(80.,198.)),'w89f520':dict(width=89.,length=520.,flat=(110.,228.),znose=450.),'w89f550':dict(width=89.,length=550.,flat=(140.,258.),znose=480.),'w92f':dict(width=92.,flat=(98.,190.))}
if __name__=='__main__':
    os.makedirs('resd',exist_ok=True)
    for nm in sys.argv[1:]:
        f,p=build(nm,**CASES[nm]); subprocess.run([sys.executable,'rho.py','par_'+nm],env=dict(os.environ,STL=f))

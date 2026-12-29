"""Junction study geometry: v14 teardrop body (revolved), one 60 x 9 mm 64A arm swept 15 deg forward, pod v4.
CFD frame: x downstream (= -Z of the CAD), arm along (0,1,1)/sqrt2, metres in the STL.
Fillet spec (root): dict(kind='const', r=)                      rolling-ball style, same radius all round
                    dict(kind='var', rf=, rb=, lt=, [ht=])      radius rf at the leading edge growing to rb at 80% chord,
                                                                then fading to a sharp point lt behind the trailing edge
delta(d)=r*(1-sqrt(1-(1-d/r)^2)) : circular arc tangent to arm and body for wall distance d<r."""
import numpy as np,os
HERE=os.path.dirname(os.path.abspath(__file__))
mm=1e-3; C0=60.0; T0=9.0; SM=124.7; ZLE0=59.7; S_REF=60.0; TANL=np.tan(np.radians(15)); SJ=58.0
_b=np.loadtxt(HERE+'/body_v14.txt'); _b=_b[np.isfinite(_b[:,1])]
def Rb(z): return np.interp(z,_b[:,0],_b[:,1],left=0,right=0)
def zle(s): return ZLE0+(s-S_REF)*TANL
def base_section(n=141):
    a=np.loadtxt(HERE+'/../arm_airfoil/naca64a014_arm.dat',skiprows=1)
    i=a[:,0].argmin(); up=a[:i+1][::-1]; lo=a[i:]
    b=np.linspace(0,np.pi,n); x=(1-np.cos(b))/2
    y=(np.interp(x,up[:,0],up[:,1])-np.interp(x,lo[:,0],lo[:,1]))/2
    y*=(T0/C0)/(2*y.max()); y=np.maximum(y,0.2/C0*np.sqrt(x))
    return x*C0,y*C0
def loop():
    x,y=base_section(); r=y[-1]; th=np.linspace(-np.pi/2,np.pi/2,9)[1:-1]
    px=np.r_[x[::-1],x[1:],x[-1]+r*np.cos(th)]; py=np.r_[y[::-1],-y[1:],r*np.sin(th)]
    P=np.c_[px,py]; t=np.roll(P,-1,0)-np.roll(P,1,0); t/=np.linalg.norm(t,axis=1)[:,None]
    n=np.c_[-t[:,1],t[:,0]]; sg=np.sign(((P-[C0/2,0])*n).sum(1)); n*=np.where(sg==0,1,sg)[:,None]
    return P,n
P0,N0=loop(); XI=np.clip(P0[:,0]/C0,0,1)
def arc(d,r):
    r=np.maximum(r,1e-9); u=np.clip(1-d/r,0,1); return r*(1-np.sqrt(np.clip(1-u*u,0,1)))
def sm(t): t=np.clip(t,0,1); return t*t*(3-2*t)
def section(d,spec):
    """d: wall distance per loop point (mm). returns loop (x from nominal LE, y)"""
    if spec is None: return P0.copy()
    if spec['kind']=='const': return P0+arc(d,spec['r'])[:,None]*N0
    rf,rb,lt=spec['rf'],spec['rb'],spec['lt']; ht=spec.get('ht',rb)
    r=(rf+(rb-rf)*sm(XI/0.8))*(1-sm((XI-0.8)/0.2)) if lt>0 else rf+(rb-rf)*sm(XI/0.8)
    Q=P0+arc(d,r)[:,None]*N0
    if lt>0:
        g=arc(d,ht)/ht; Q[:,0]+=lt*g*XI**2
        # keep some thickness in the stretched tail: wedge from the 80% chord thickness to zero at the new TE
        w=sm((XI-0.8)/0.2)*g; yb=np.interp(0.8*C0,*base_section())+arc(d,rb)*0+0
        xe=C0+lt*g; x8=0.8*C0+lt*g*0.64
        wedge=np.sign(P0[:,1])*(yb+arc(d,rb))*np.clip((xe-Q[:,0])/np.maximum(xe-x8,1e-9),0,1)
        Q[:,1]=np.where(XI>0.8,np.where(np.abs(wedge)>np.abs(Q[:,1]),wedge*w+Q[:,1]*(1-w),Q[:,1]),Q[:,1])
    return Q
def arm_grid(spec):
    s=np.unique(np.r_[np.arange(1.5,50,0.15),np.arange(50,SM-18,1.0),np.linspace(SM-18,SM,10)])
    G=np.zeros((len(s),len(P0)+1,3)); er=np.array([0,1,1])/np.sqrt(2); en=np.array([0,-1,1])/np.sqrt(2)
    for i,si in enumerate(s):
        P=P0.copy()
        for it in range(6):
            d=si-Rb(zle(si)-P[:,0]); P=section(d,spec)
        x=-(zle(si)-P[:,0])
        G[i,:-1]=x[:,None]*[1,0,0]+si*er+P[:,1][:,None]*en; G[i,-1]=G[i,0]
    return s,G*mm
def tri_grid(S):
    a,b,c,d=S[:-1,:-1],S[1:,:-1],S[1:,1:],S[:-1,1:]; T=np.r_[np.stack([a,b,c],2).reshape(-1,3,3),np.stack([a,c,d],2).reshape(-1,3,3)]
    ar=np.linalg.norm(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]),axis=1); return T[ar>1e-16]
def cap(q): m=q[:-1].mean(0); return np.stack([np.broadcast_to(m,q[1:].shape),q[1:],q[:-1]],1)
def rev(z,r,nphi,off=(0,0)):
    p=np.linspace(0,2*np.pi,nphi+1); return np.stack([np.repeat(-z[:,None],nphi+1,1),off[0]+r[:,None]*np.cos(p),off[1]+r[:,None]*np.sin(p)],-1)*mm
def parts(spec,xj0=-85.0):
    """dict name -> triangles. bodyj / armroot are the finely meshed junction patches."""
    z=np.unique(np.r_[np.linspace(-70,-60,30),np.arange(-60,400,1.0),np.linspace(400,420,120)])[::-1]; r=Rb(z); r[0]=0
    zt=np.r_[z,-70.0]; rt=np.r_[r,0.0]                       # close the blunt tail tip
    B=rev(zt,rt,180); x=-zt; j=x>=xj0
    k=np.argmax(j); out=dict(body=tri_grid(B[:k+1]),bodyj=tri_grid(B[k:]))
    s,G=arm_grid(spec); i=np.searchsorted(s,SJ)
    out['armroot']=np.r_[tri_grid(G[:i+1]),cap(G[0])]; out['armout']=np.r_[tri_grid(G[i:]),cap(G[-1])]
    pd=np.loadtxt(HERE+'/../whole_drone/pod_outline.csv',delimiter=',',comments='#')
    zp=87.0-pd[:,0]; rp=pd[:,1].copy(); rp[0]=rp[-1]=0
    out['pod']=tri_grid(rev(zp,rp,120,(SM/np.sqrt(2),SM/np.sqrt(2))))
    return out
def write(f,spec,mirror=False):
    P=parts(spec)
    if mirror: P={n:np.r_[T,(T*[1,1,-1])[:,::-1]] for n,T in P.items()}
    with open(f,'w') as o:
        for n,T in P.items():
            N=np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]); N/=np.linalg.norm(N,axis=1)[:,None]
            o.write('solid %s\n'%n)
            A=np.c_[N,T.reshape(-1,9)]
            o.write(''.join('facet normal %g %g %g\nouter loop\nvertex %.9g %.9g %.9g\nvertex %.9g %.9g %.9g\nvertex %.9g %.9g %.9g\nendloop\nendfacet\n'%tuple(a) for a in A))
            o.write('endsolid %s\n'%n)
    return {n:len(T) for n,T in P.items()}
if __name__=='__main__':
    import sys,json
    print(write(sys.argv[1],json.loads(sys.argv[2]) if len(sys.argv)>2 and sys.argv[2]!='none' else None))

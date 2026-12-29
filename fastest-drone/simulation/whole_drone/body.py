"""Axisymmetric body profiles + body-fitted OpenFOAM wedge mesh (written straight to polyMesh)."""
import numpy as np, os
def fan_offset(x,r,rho):
    """offset an open convex/smooth profile (axis->axis) by rho, filling corners with arcs.
    returns arclen-param dense arrays x,r,theta(normal angle from -x axis ... pi at tail)"""
    p=np.c_[x,r]; d=np.diff(p,axis=0); keep=np.hypot(*d.T)>1e-9; 
    p=np.r_[p[:1],p[1:][keep]]; d=np.diff(p,axis=0)
    a=np.pi/2-np.arctan2(d[:,1],d[:,0])     # normal angle measured from -x : 0=nose, pi=tail
    an=np.r_[0.,a,np.pi]; X=[];R=[];T=[]
    for i in range(len(p)):
        t0,t1=an[i],an[i+1]; n=int(abs(t1-t0)/np.radians(.25))+2
        t=np.linspace(t0,t1,n) if abs(t1-t0)>np.radians(1.5) or i in(0,len(p)-1) else np.array([(t0+t1)/2])
        X+=list(p[i,0]-rho*np.cos(t)); R+=list(p[i,1]+rho*np.sin(t)); T+=list(t)
    return map(np.array,(X,R,T))
def profile(kind,L,D,rho=None,nose=.35,tail=.45,ntail=2.0,base=0.0):
    """nose / parallel middle / tail body. nose,tail are fractions of L; base = blunt base dia / D"""
    Rm=D/2; rho=rho or .025*D; l=L-2*rho; R=Rm-rho
    Ln,Lt=nose*L-rho,tail*L-rho
    if kind=='ellipsoid': Ln=Lt=l/2
    if kind=='cylinder': Ln=Lt=0
    if kind=='hemicyl': Ln=Lt=R
    if kind=='bullet': Ln,Lt=nose*L,0
    if kind=='cone': Ln,Lt=0,0
    t=np.linspace(0,np.pi/2,400); xs,rs=[0.],[0.]
    if Ln>0: xs+=list(Ln*(1-np.cos(t[1:]))); rs+=list(R*np.sin(t[1:]))
    else: xs+=[0.]; rs+=[R]
    xs+=[l-Lt]; rs+=[R]
    if Lt>0:
        if kind in('ellipsoid','hemicyl'): xs+=list(l-Lt+Lt*np.sin(t[1:])); rs+=list(R*np.cos(t[1:]))
        else:
            z=np.linspace(0,1,400)[1:]; rb=max(base*Rm-rho,0)
            xs+=list(l-Lt+Lt*z); rs+=list(R-(R-rb)*z**ntail)
    if rs[-1]>1e-9: xs.append(l); rs.append(0.)
    rs=np.maximum(rs,0); x,r,t=fan_offset(np.array(xs),rs,rho); x=x+rho
    return x,np.maximum(r,0),t
def suboff():
    ft=.3048; Rm=.8333333; x=np.r_[3.333333*np.linspace(0,1,1500)**3,np.linspace(3.34,10.6458,60),np.linspace(10.65,13.979167,800)[0:],13.979167+.3125*np.sin(np.linspace(0,np.pi/2,300))[1:]]
    r=np.zeros_like(x)
    for i,q in enumerate(x):
        if q<=3.333333:
            z=.3*q-1; r[i]=Rm*max(1.126395101*q*z**4+.442874707*q*q*z**3+1-z**4*(1.2*q+1),0)**(1/2.1)
        elif q<=10.645833: r[i]=Rm
        elif q<=13.979167:
            h,K0,K1=.1175,10,44.6244; s=(13.979167-q)/3.333333
            r[i]=Rm*np.sqrt(h*h+h*K0*s**2+(20-20*h*h-4*h*K0-K1/3)*s**3+(-45+45*h*h+6*h*K0+K1)*s**4+(36-36*h*h-4*h*K0-K1)*s**5+(-10+10*h*h+h*K0+K1/3)*s**6)
        else: r[i]=.1175*Rm*np.sqrt(max(1-(3.2*q-44.733333)**2,0))
    x,r=x*ft,r*ft; r[0]=r[-1]=0
    p=np.c_[x,r]; d=np.gradient(p,axis=0); t=np.pi/2-np.arctan2(d[:,1],d[:,0]); t[0]=0;t[-1]=np.pi
    return x,r,t
def geom(x,r):
    ds=np.hypot(np.diff(x),np.diff(r)); rm=(r[1:]+r[:-1])/2
    return dict(L=x[-1]-x[0],D=2*r.max(),Swet=2*np.pi*(rm*ds).sum(),Vol=np.pi*(np.diff(x)*(r[1:]**2+r[1:]*r[:-1]+r[:-1]**2)/3).sum())
def nodes(x,r,t,hmax,dth,grow=.12):
    s=np.r_[0,np.cumsum(np.hypot(np.diff(x),np.diff(r)))]
    k,ix=np.unique(s,return_index=True); 
    S=np.unique(np.r_[np.linspace(0,s[-1],8000),s]); T=np.interp(S,k,t[ix]); 
    S=np.linspace(0,s[-1],20001); T=np.interp(S,k,t[ix]); kap=np.abs(np.gradient(T,S))
    h=np.minimum(hmax,dth/np.maximum(kap,1e-9)); h=np.minimum(h,s[-1]/20)
    for i in range(1,len(S)): h[i]=min(h[i],h[i-1]+grow*(S[i]-S[i-1]))
    for i in range(len(S)-2,-1,-1): h[i]=min(h[i],h[i+1]+grow*(S[i+1]-S[i]))
    q=np.r_[0,np.cumsum(np.diff(S)*2/(h[1:]+h[:-1]))]; N=int(np.ceil(q[-1]))
    si=np.interp(np.linspace(0,q[-1],N+1),q,S)
    f=lambda a:np.interp(si,k,a[ix])
    return si,f(x),f(r),f(t)
def mesh(case,x,r,t,y1,L,hmax,dth,gr=1.15,far=30,wedge=np.radians(2.5),bl=.3):
    s,xb,rb,tb=nodes(x,r,t,hmax,dth); rb[0]=rb[-1]=0; tb[0]=0; tb[-1]=np.pi
    mono=np.maximum.accumulate(tb); mono2=np.minimum.accumulate(tb[::-1])[::-1]; tm=(mono+mono2)/2
    for _ in range(400): 
        if np.allclose(tm,tb,atol=2e-3): break
        tm[1:-1]=.25*tm[:-2]+.5*tm[1:-1]+.25*tm[2:]
    d=[0.,y1]
    while d[-1]<far*L: d.append(d[-1]+min((d[-1]-d[-2])*gr,.25*d[-1]+y1*9))
    d=np.array(d); ni,nj=len(s)-1,len(d)-1
    w=np.clip(d/(bl*L),0,1); w=w*w*(3-2*w)
    X=np.empty((nj+1,ni+1));Y=X.copy(); px,py=xb.copy(),rb.copy(); X[0],Y[0]=px,py
    for j in range(1,nj+1):
        a=tb*(1-w[j])+tm*w[j]; dd=d[j]-d[j-1]
        px=px-dd*np.cos(a); py=py+dd*np.sin(a); py[0]=py[-1]=0; X[j],Y[j]=px,py
    if case is None or not wedge: return ni,nj,X,Y
    # points: axis nodes single, others front/back
    pid=np.empty((nj+1,ni+1,2),int); P=[]
    c,sn=np.cos(wedge/2),np.sin(wedge/2)
    for j in range(nj+1):
        for i in range(ni+1):
            if i in(0,ni): pid[j,i]=len(P); P.append((X[j,i],0,0))
            else:
                pid[j,i,0]=len(P); P.append((X[j,i],Y[j,i]*c,-Y[j,i]*sn)); pid[j,i,1]=len(P); P.append((X[j,i],Y[j,i]*c,Y[j,i]*sn))
    cid=lambda i,j:i+j*ni
    def quad(l):
        o=[]; [o.append(v) for v in l if v not in o]; return o
    fi=lambda i,j:quad([pid[j,i,0],pid[j+1,i,0],pid[j+1,i,1],pid[j,i,1]])   # i-const face
    fj=lambda i,j:quad([pid[j,i,0],pid[j,i,1],pid[j,i+1,1],pid[j,i+1,0]])   # j-const face
    Pn=np.array(P); F=[];O=[];Nn=[]
    cc=lambda i,j:(Pn[[pid[j,i,0],pid[j,i,1],pid[j,i+1,0],pid[j,i+1,1],pid[j+1,i,0],pid[j+1,i,1],pid[j+1,i+1,0],pid[j+1,i+1,1]]]).mean(0)
    def orient(f,own):
        q=Pn[f]; n=np.zeros(3)
        for a in range(1,len(f)-1): n+=np.cross(q[a]-q[0],q[a+1]-q[0])
        return f if n@(q.mean(0)-own)>0 else f[::-1]
    for j in range(nj):
        for i in range(ni):
            C=cc(i,j)
            if i<ni-1: F.append(orient(fi(i+1,j),C));O.append(cid(i,j));Nn.append(cid(i+1,j))
            if j<nj-1: F.append(orient(fj(i,j+1),C));O.append(cid(i,j));Nn.append(cid(i,j+1))
    bnd=[]
    def patch(name,typ,lst):
        bnd.append((name,typ,len(lst),len(F)))
        for f,o,C in lst: F.append(orient(f,C));O.append(o)
    patch('body','wall',[(fj(i,0),cid(i,0),cc(i,0)) for i in range(ni)])
    patch('farfield','patch',[(fj(i,nj),cid(i,nj-1),cc(i,nj-1)) for i in range(ni)])
    for k,nm in((0,'front'),(1,'back')):
        patch(nm,'wedge',[(quad([pid[j,i,k],pid[j,i+1,k],pid[j+1,i+1,k],pid[j+1,i,k]]),cid(i,j),cc(i,j)) for j in range(nj) for i in range(ni)])
    m=case+'/constant/polyMesh'; os.makedirs(m,exist_ok=True)
    H=lambda c,o:'FoamFile{version 2.0;format ascii;class %s;location "constant/polyMesh";object %s;}\n'%(c,o)
    open(m+'/points','w').write(H('vectorField','points')+'%d\n(\n'%len(P)+'\n'.join('(%.12g %.12g %.12g)'%tuple(p) for p in P)+'\n)\n')
    open(m+'/faces','w').write(H('faceList','faces')+'%d\n(\n'%len(F)+'\n'.join('%d(%s)'%(len(f),' '.join(map(str,f))) for f in F)+'\n)\n')
    for nm,l in(('owner',O),('neighbour',Nn)): open(m+'/'+nm,'w').write(H('labelList',nm)+'%d\n(\n'%len(l)+'\n'.join(map(str,l))+'\n)\n')
    open(m+'/boundary','w').write(H('polyBoundaryMesh','boundary')+'%d\n(\n'%len(bnd)+''.join('%s{type %s;nFaces %d;startFace %d;}\n'%b for b in bnd)+')\n')
    # smooth starting velocity (unit freestream along x): slips along the body, power-law boundary layer
    dc=(d[1:]+d[:-1])/2; tc=(tb[1:]+tb[:-1])/2; sp=np.minimum(1,(dc/(.02*L))**(1/7.))*np.minimum(1,dc/(4*y1)+.05); ww=np.clip(dc/(.25*L),0,1)
    tx,ty=np.sin(tc),np.cos(tc)
    global INIT; INIT=np.array([((tx[i]**2*(1-ww[j])+ww[j])*sp[j],tx[i]*ty[i]*(1-ww[j])*sp[j],0) for j in range(nj) for i in range(ni)])
    np.save(case+'/init.npy',INIT)
    return ni,nj,X,Y

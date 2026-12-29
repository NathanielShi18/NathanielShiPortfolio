"""3D mesh: revolve the 2D grid, then warp each cross-section with a conformal (angle-preserving) map
   z = zeta + a1 R^2/zeta + a3 R^4/zeta^3 : a1 flattens to an ellipse, a3 pulls the sides into chines."""
from su2 import *
def section(a1,a3,n=721):
    p=np.linspace(0,2*np.pi,n); return (1+a1)*np.cos(p)+a3*np.cos(3*p),(1-a1)*np.sin(p)-a3*np.sin(3*p)
def area(a1,a3): return np.pi*(1-a1*a1-3*a3*a3)
def warp(Y,R,phi,a1,a3):
    Y=np.maximum(Y,1e-30); q=R/Y
    w=Y*((1+a1*q**2)*np.cos(phi)+a3*q**4*np.cos(3*phi)); h=Y*((1-a1*q**2)*np.sin(phi)-a3*q**4*np.sin(3*phi)); return w,h
def write3d(case,X,Y,a1f,a3f,nphi,half=False):
    """x stream, y = up (thin direction), z = side (wide). quarter: phi 0..90 ; half: phi -90..90 (for angle of attack)"""
    os.makedirs(case,exist_ok=True); nj,ni=X.shape[0]-1,X.shape[1]-1; ph=np.linspace(-np.pi/2 if half else 0,np.pi/2,nphi+1); nk=nphi
    R=Y[0]; xb=X[0]; a1,a3=a1f(xb),a3f(xb)
    idx=np.empty((nk+1,nj+1,ni+1),int); P=[]; c=0
    idx[:,:,0]=np.arange(nj+1); P.append(np.c_[X[:,0],0*X[:,0],0*X[:,0]]); c=nj+1
    idx[:,:,ni]=c+np.arange(nj+1); P.append(np.c_[X[:,ni],0*X[:,0],0*X[:,0]]); c+=nj+1
    for k in range(nk+1):
        w,h=warp(Y[:,1:ni],R[1:ni],ph[k],a1[1:ni],a3[1:ni]); sc=(1-a1**2-3*a3**2)**-.5; w,h=w*sc[1:ni],h*sc[1:ni]
        if k in(0,nk): 
            if half or k==nk: w=0*w
            else: h=0*h
        idx[k,:,1:ni]=c+np.arange((nj+1)*(ni-1)).reshape(nj+1,ni-1); c+=(nj+1)*(ni-1); P.append(np.c_[X[:,1:ni].ravel(),h.ravel(),w.ravel()])
    P=np.concatenate(P); I=idx
    A=lambda dk,dj,di,s:I[dk:nk+dk,dj:nj+dj,di+s.start:di+s.stop].reshape(-1)
    m=slice(1,ni-1); hexa=np.stack([A(0,0,0,m),A(0,0,1,m),A(0,1,1,m),A(0,1,0,m),A(1,0,0,m),A(1,0,1,m),A(1,1,1,m),A(1,1,0,m)],1)
    f=slice(0,1); p1=np.stack([A(0,0,0,f),A(0,0,1,f),A(1,0,1,f),A(0,1,0,f),A(0,1,1,f),A(1,1,1,f)],1)
    l=slice(ni-1,ni); p2=np.stack([A(0,0,1,l),A(1,0,0,l),A(0,0,0,l),A(0,1,1,l),A(1,1,0,l),A(0,1,0,l)],1)
    pr=np.r_[p1,p2]
    def vol(e): # signed check on first corner
        a=P[e]; return a
    def surf_(j):
        q=np.stack([I[:-1,j,1:ni-1],I[:-1,j,2:ni],I[1:,j,2:ni],I[1:,j,1:ni-1]],-1).reshape(-1,4)
        t=np.r_[np.stack([I[:-1,j,0],I[:-1,j,1],I[1:,j,1]],-1),np.stack([I[:-1,j,ni-1],I[:-1,j,ni],I[1:,j,ni-1]],-1)]; return q,t
    pl=lambda k:np.stack([I[k,:-1,:-1],I[k,:-1,1:],I[k,1:,1:],I[k,1:,:-1]],-1).reshape(-1,4)
    row=lambda c,E:''.join((str(c)+' %d'*E.shape[1]+'\n')%tuple(e) for e in E)
    with open(case+'/m.su2','w') as o:
        o.write('NDIME= 3\nNELEM= %d\n'%(len(hexa)+len(pr))+row(12,hexa)+row(13,pr)+'NPOIN= %d\n'%len(P)+''.join('%.12g %.12g %.12g\n'%tuple(p) for p in P))
        mk=[('body',)+surf_(0),('far',)+surf_(nj)]
        o.write('NMARK= %d\n'%(3 if half else 4))
        for n,q,t in mk: o.write('MARKER_TAG= %s\nMARKER_ELEMS= %d\n'%(n,len(q)+len(t))+row(9,q)+row(5,t))
        if half:
            q=np.r_[pl(0),pl(nk)]; o.write('MARKER_TAG= symz\nMARKER_ELEMS= %d\n'%len(q)+row(9,q))
        else:
            for n,k in(('symy',0),('symz',nk)): q=pl(k); o.write('MARKER_TAG= %s\nMARKER_ELEMS= %d\n'%(n,len(q))+row(9,q))
    # body surface for pictures / wetted area (one quarter or half)
    return P,I
def bodygeom(P,I,quarter):
    S=P[I[:,0,:]]; a,b,c,d=S[:-1,:-1],S[:-1,1:],S[1:,1:],S[1:,:-1]; n=np.cross(c-a,d-b)/2; return np.linalg.norm(n,axis=-1).sum()*(4 if quarter else 2),abs(n[...,0]).sum()/2*(4 if quarter else 2),S

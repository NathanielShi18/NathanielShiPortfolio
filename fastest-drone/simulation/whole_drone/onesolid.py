"""Split the one-solid drone STL into body / pod / arm regions (for mesh refinement levels and force split only; the surface stays one sealed solid). Arm region includes the fillets. Writes the quarter ASCII STL for rho.py (STL=...)."""
import numpy as np,cadstl,sys
f,out=sys.argv[1],sys.argv[2]; T=cadstl.load(f); zmax=T[...,2].max(); C=T.mean(1); r=np.hypot(C[:,0],C[:,1]); th=np.degrees(np.arctan2(abs(C[:,1]),abs(C[:,0])))
P=T.reshape(-1,3); rp=np.hypot(P[:,0],P[:,1]); tp=np.degrees(np.arctan2(abs(P[:,1]),abs(P[:,0]))); m=(abs(tp-45)>30)   # body outline from points near the symmetry planes, away from the arms
zb=np.linspace(P[:,2].min(),zmax,400); rb=np.array([rp[m&(abs(P[:,2]-z)<4)].max() if (m&(abs(P[:,2]-z)<4)).any() else 0 for z in zb])
import os; c=float(os.environ.get('RPOD',114.8))/2**.5; dp=np.hypot(abs(C[:,0])-c,abs(C[:,1])-c)
lab=np.where(dp<22.6,'pod',np.where(r<np.interp(C[:,2],zb,rb)+1.0,'body','arm'))
with open(out,'w') as o:
    for k in('body','pod','arm'):
        t=T[lab==k]; Q=np.stack([(zmax-t[...,2])*1e-3,t[...,0]*1e-3,t[...,1]*1e-3],-1)[:,::-1]; Q=Q[(Q[...,1].max(1)>-.004)&(Q[...,2].max(1)>-.004)]; N=np.cross(Q[:,1]-Q[:,0],Q[:,2]-Q[:,0]); N/=np.maximum(np.linalg.norm(N,axis=1),1e-30)[:,None]
        A=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1).sum()/200
        o.write('solid %s\n'%k+''.join('facet normal %g %g %g\nouter loop\nvertex %.8g %.8g %.8g\nvertex %.8g %.8g %.8g\nvertex %.8g %.8g %.8g\nendloop\nendfacet\n'%(tuple(a)+tuple(q.ravel())) for q,a in zip(Q,N))+'endsolid %s\n'%k); print(k,len(Q),'area cm2 (whole)',round(A,1))
print('zmax',zmax,'solids',cadstl.split(T)[0])

"""Read the CAD model's binary STL (mm, +Z = flight direction), split it into its separate solids, name them, write an ASCII multi-region STL in metres with flow along +x (nose at x=0)."""
import numpy as np,sys
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
def load(f):
    b=open(f,'rb').read(); n=int.from_bytes(b[80:84],'little'); a=np.frombuffer(b,dtype=np.dtype([('n','<3f4'),('v','<9f4'),('a','<u2')]),count=n,offset=84); return a['v'].reshape(-1,3,3).astype(float)
def split(T):
    V,inv=np.unique(np.round(T.reshape(-1,3),3),axis=0,return_inverse=True); F=inv.reshape(-1,3)
    g=coo_matrix((np.ones(len(F)*2),(np.r_[F[:,0],F[:,1]],np.r_[F[:,1],F[:,2]])),shape=(len(V),)*2); n,lab=connected_components(g,directed=False); return n,lab[F[:,0]]
def convert(f,out=None,sel=None):
    T=load(f); zmax=T[...,2].max(); n,lab=split(T); parts={}; info=[]
    for i in range(n):
        t=T[lab==i]; P=t.reshape(-1,3); r=np.hypot(P[:,0],P[:,1]); c=P.mean(0); ext=np.ptp(P,axis=0)
        if r.min()<1 and ext[2]>300: k='body'
        else:
            th=np.degrees(np.arctan2(c[1],c[0]))%90; diag=abs(th-45)<10
            rc=np.hypot(c[0],c[1]); rr=np.hypot(P[:,0]-c[0],P[:,1]-c[1]).max()
            k='fin' if ext.min()<3.5 else ('pod' if rr<30 and rc>80 else 'arm')
        parts.setdefault(k,[]).append(t); info.append((k,len(t),c.round(1).tolist(),ext.round(1).tolist(),round(r.min(),1),round(r.max(),1)))
    if out:
        with open(out,'w') as o:
            for k,ts in parts.items():
                if sel and k not in sel: continue
                t=np.concatenate(ts); Q=np.stack([(zmax-t[...,2])*1e-3,t[...,0]*1e-3,t[...,1]*1e-3],-1)[:,::-1]  # mirrored map -> flip winding
                keep=(Q[...,1].max(1)>-.004)&(Q[...,2].max(1)>-.004); Q=Q[keep]
                N=np.cross(Q[:,1]-Q[:,0],Q[:,2]-Q[:,0]); N/=np.maximum(np.linalg.norm(N,axis=1),1e-30)[:,None]
                o.write('solid %s\n'%k+''.join('facet normal %g %g %g\nouter loop\nvertex %.8g %.8g %.8g\nvertex %.8g %.8g %.8g\nvertex %.8g %.8g %.8g\nendloop\nendfacet\n'%(tuple(nn)+tuple(q.ravel())) for q,nn in zip(Q,N))+'endsolid %s\n'%k)
    return info,zmax
if __name__=='__main__':
    info,z=convert(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else None); print(z); [print(i) for i in info]

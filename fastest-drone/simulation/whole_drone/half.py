"""Half model (symmetry plane y=0 between the arms, X layout) pitched by alpha: normal force, pitching moment and centre of pressure per part.
Usage: python3 half.py <cad case> [alpha_deg]"""
import numpy as np,sys,os,json,cadstl,drone_h as D
XP=0.25
def convert_half(f,out,alpha):
    T=cadstl.load(f); zmax=T[...,2].max(); n,lab=cadstl.split(T); parts={}
    if n==1:      # one fused solid: split triangles into regions by position (pods at 81.2,+-81.2; arms on the diagonals)
        c=T.mean(1); r=np.hypot(c[:,0],c[:,1]); PA=float(os.environ.get('PODR','114.8'))/np.sqrt(2); dpod=np.hypot(abs(c[:,0])-PA,abs(c[:,1])-PA)
        perp=abs(abs(c[:,0])-abs(c[:,1]))/np.sqrt(2)
        pod=dpod<24; arm=(~pod)&(perp<14)&(r>25)&(c[:,2]<215)
        keep=c[:,0]>-6
        parts={'body':[T[keep&~pod&~arm]],'arm':[T[keep&arm]],'pod':[T[keep&pod]]}; n=0
    for i in range(n):
        t=T[lab==i]; P=t.reshape(-1,3); r=np.hypot(P[:,0],P[:,1]); c=P.mean(0); ext=np.ptp(P,axis=0)
        if r.min()<1 and ext[2]>300: k='body'
        else:
            rc=np.hypot(c[0],c[1]); rr=np.hypot(P[:,0]-c[0],P[:,1]-c[1]).max(); k='pod' if rr<30 and rc>80 else 'arm'
            if c[0]<0: continue
        parts.setdefault(k,[]).append(t)
    a=np.radians(alpha); ca,sa=np.cos(a),np.sin(a)
    with open(out,'w') as o:
        for k,ts in parts.items():
            t=np.concatenate(ts); Q=np.stack([(zmax-t[...,2])*1e-3,t[...,0]*1e-3,t[...,1]*1e-3],-1)[:,::-1]
            Q=Q[Q[...,1].max(1)>-.004]
            x=Q[...,0]-XP; z=Q[...,2]; Q=np.stack([XP+x*ca+z*sa,Q[...,1],-x*sa+z*ca],-1)
            N=np.cross(Q[:,1]-Q[:,0],Q[:,2]-Q[:,0]); N/=np.maximum(np.linalg.norm(N,axis=1),1e-30)[:,None]
            o.write('solid %s\n'%k+''.join('facet normal %g %g %g\nouter loop\nvertex %.8g %.8g %.8g\nvertex %.8g %.8g %.8g\nvertex %.8g %.8g %.8g\nendloop\nendfacet\n'%(tuple(nn)+tuple(q.ravel())) for q,nn in zip(Q,N))+'endsolid %s\n'%k)
def run(name,alpha=2.0,n=480):
    tag='%s_a%g'%(name,alpha); res='resd/h_%s.json'%tag
    if os.path.exists(res): return json.load(open(res))
    os.makedirs('runsd',exist_ok=True); case='runsd/h_'+tag; os.system('rm -rf '+case); parts=('body','pod','arm')
    tmp=case+'.stl'; convert_half(os.environ.get('CADDIR','cad/')+'%s.stl'%name,tmp,alpha)
    D.build(case,0,parts,n=n,cad=tmp)
    for c in (['blockMesh'],['snappyHexMesh','-overwrite'],['simpleFoam']):
        if D.sh(case,*c): return dict(fail=c[0],log=open(case+'/log').read()[-500:])
    m=D.Mesh(case); m.parts=['d_'+p for p in parts]; ts=sorted(int(d) for d in os.listdir(case) if d.isdigit() and d!='0')
    a=np.radians(alpha); exb=np.array([np.cos(a),0,-np.sin(a)]); ezb=np.array([np.sin(a),0,np.cos(a)]); q=.5*D.V**2
    out=dict(name=name,alpha=alpha,cells=int(m.n),steps=ts)
    for p in parts:
        S,A,nn,ow,fc=m.patch('d_'+p); rows=[]
        for t in ts[-4:]:
            f=m.force(t,'d_'+p); dF=(f['cp'][:,None]*q*S+f['tau']*A[:,None])/q*2      # m2 per face, both halves
            r=fc-[XP,0,0]; xb=r@exb; zb=r@ezb; Nf=dF@ezb; Af=dF@exb
            My=(zb*Af-xb*Nf).sum()       # about the pivot, + = nose towards +z_b (nose-up for flow from -z_b ... see sign note in README)
            up=fc[:,2]>0
            rows.append([Af.sum()*1e4,Nf.sum()*1e4,My*1e4,(xb*Nf).sum()/Nf.sum()+XP,Nf[up].sum()*1e4,Nf[~up].sum()*1e4,(dF[:,1]).sum()*1e4])
        out[p]=rows
    json.dump(out,open(res,'w'),default=float); return out
if __name__=='__main__':
    o=run(sys.argv[1],float(sys.argv[2]) if len(sys.argv)>2 else 2.0); print(json.dumps(o)[:1500])

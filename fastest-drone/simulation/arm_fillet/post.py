"""Wall forces from saved steps. python3 post.py case -> json. Drag area in cm2 for the whole drone (x4)."""
import numpy as np,os,re,sys,json
V=194.444; NU=1.46e-5; PARTS=('body','bodyj','armroot','armout','pod')
def body(t):
    a=t.index('\n(\n'); return t[a+3:t.rindex('\n)')]
def flist(t,vec):
    a=t.index('(\n',t.index('List<')); b=t.index('\n)',a); return np.array(t[a+1:b].replace('(',' ').replace(')',' ').split(),float).reshape((-1,3) if vec else -1)
class Mesh:
    def __init__(o,case):
        m=case+'/constant/polyMesh/'; o.case=case; bd=open(m+'boundary').read()
        o.pt={n:(int(a),int(b)) for n,a,b in re.findall(r'(\w+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);',bd)}
        P=np.array(body(open(m+'points').read()).replace('(',' ').replace(')',' ').split(),float).reshape(-1,3)
        f=np.array(body(open(m+'faces').read()).replace('(',' ').replace(')',' ').split(),np.int64)
        nf=[];i=0;L=len(f)
        while i<L: nf.append(i); i+=f[i]+1
        st=np.array(nf); cnt=f[st]; fc=np.zeros((len(st),3))
        for c in np.unique(cnt):
            k=cnt==c; idx=st[k][:,None]+1+np.arange(c); fc[k]=P[f[idx]].mean(1)
        o.P,o.f,o.st,o.cnt,o.fc=P,f,st,cnt,fc
        gi=lambda n:np.array(body(open(m+n).read()).split(),int); own,nb=gi('owner'),gi('neighbour'); o.own=own; n=own.max()+1
        C=np.zeros((n,3)); w=np.zeros(n); np.add.at(C,own,fc); np.add.at(w,own,1); np.add.at(C,nb,fc[:len(nb)]); np.add.at(w,nb,1); o.C=C/w[:,None]; o.n=n
    def patch(o,p):
        n,s=o.pt[p]; S=np.zeros((n,3))
        for j in range(n):
            v=o.P[o.f[o.st[s+j]+1:o.st[s+j]+1+o.cnt[s+j]]]; S[j]=np.cross(v[1:-1]-v[0],v[2:]-v[0]).sum(0)/2
        A=np.linalg.norm(S,axis=1); return S,A,S/A[:,None],o.own[s:s+n],o.fc[s:s+n]
def nutpatch(t,p):
    i=t.index('\n    '+p+'\n'); i=t.index('value',i); return flist(t[i:],0) if 'nonuniform' in t[i:i+40] else 0.
def run(case):
    M=2e4 if 'aoa' in json.load(open(case+'/spec.json'))['kw'] else 4e4
    m=Mesh(case); ts=sorted(int(d) for d in os.listdir(case) if d.isdigit() and d!='0'); q=.5*V*V; out=dict(cells=int(m.n),steps=ts)
    pc={p:m.patch(p) for p in PARTS}
    for t in ts:
        d=case+'/%d/'%t; pr=flist(open(d+'p').read(),0); U=flist(open(d+'U').read(),1); tn=open(d+'nut').read(); tot=0
        for p in PARTS:
            S,A,n,ow,fc=pc[p]; nut=nutpatch(tn,p); y=abs(((fc-m.C[ow])*n).sum(1)); u=U[ow]; ut=u-(u*n).sum(1)[:,None]*n
            tau=(NU+nut)[:,None]*ut/y[:,None] if np.ndim(nut) else NU*ut/y[:,None]
            Fp=(pr[ow][:,None]*S).sum(0)/q*M; Ff=(tau*A[:,None]).sum(0)/q*M
            yp=np.sqrt(np.linalg.norm(tau,axis=1))*y/NU
            out.setdefault(p,[]).append(dict(Ap=Fp[0],Af=Ff[0],Fy=Fp[1]+Ff[1],Fz=Fp[2]+Ff[2],area=A.sum()*M,yp=float(np.median(yp)),sep=float(A[ut[:,0]<0].sum()*M)))
            tot+=Fp[0]+Ff[0]
        out.setdefault('tot',[]).append(tot)
    return out
if __name__=='__main__':
    for c in sys.argv[1:]:
        o=run('runs/'+c); o['spec']=json.load(open('runs/'+c+'/spec.json')); json.dump(o,open('res/%s.json'%c,'w'),default=float)
        L=-1; print(c,'cells',o['cells'],'tot',[round(v,3) for v in o['tot']]); print('  ',{p:[round(o[p][L][k],3) for k in('Ap','Af','area','yp','sep')] for p in PARTS})

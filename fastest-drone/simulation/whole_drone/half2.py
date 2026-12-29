"""Stability check, version 2: half model (symmetry y=0, X layout), geometry NOT rotated, one mesh per arm position,
freestream tilted by +a and -a in the x-z plane. Derivatives use (F(+a)-F(-a))/2 so mesh-induced lift offsets cancel.
Usage: python3 half2.py mesh <cad case> ;  python3 half2.py solve <cad case> <alpha>;  python3 half2.py post <cad case> <alpha>"""
import numpy as np,sys,os,json,re,half,drone_h as D
V=D.V
def mesh(name):
    case='runsd/m_'+name; os.system('rm -rf '+case); os.makedirs('runsd',exist_ok=True); tmp=case+'.stl'
    half.convert_half(os.environ.get('CADDIR','cad/')+'%s.stl'%name,tmp,0.0)
    D.build(case,0,('body','pod','arm'),n=300,cad=tmp)
    for c in (['blockMesh'],['snappyHexMesh','-overwrite']):
        if D.sh(case,*c): raise SystemExit('fail '+c[0])
def solve(name,alpha):
    src='runsd/m_'+name; case='runsd/s_%s_a%+g'%(name,alpha); os.system('rm -rf %s; cp -r %s %s'%(case,src,case))
    a=np.radians(alpha); Uv='(%.5f 0 %.5f)'%(V*np.cos(a),V*np.sin(a))
    for f in ('U','p','k','omega','nut'):
        t=open(case+'/0/'+f).read()
        if f=='U':
            t=t.replace('(%g 0 0)'%V,Uv)
            fs='type freestreamVelocity;freestreamValue uniform %s;value uniform %s;'%(Uv,Uv)
        elif f=='p': fs='type freestreamPressure;freestreamValue uniform 0;value uniform 0;'
        elif f=='nut': fs='type calculated;value uniform 0;'
        else:
            v=re.search(r'internalField uniform ([^;]+);',t).group(1); fs='type inletOutlet;inletValue uniform %s;value uniform %s;'%(v,v)
        t=re.sub(r'side\{[^}]*\}','side{%s}'%fs,t); t=t.replace('symZ{type slip;}','symZ{%s}'%fs)
        open(case+'/0/'+f,'w').write(t)
    if D.sh(case,'simpleFoam'): return dict(fail=1,log=open(case+'/log').read()[-400:])
    return post(name,alpha)
def post(name,alpha):
    case='runsd/s_%s_a%+g'%(name,alpha); parts=('body','pod','arm')
    m=D.Mesh(case); m.parts=['d_'+p for p in parts]; ts=sorted(int(d) for d in os.listdir(case) if d.isdigit() and d!='0'); q=.5*V**2
    out=dict(name=name,alpha=alpha,cells=int(m.n),steps=ts)
    for p in parts:
        S,A,nn,ow,fc=m.patch('d_'+p); rows=[]
        for t in ts[-2:]:
            f=m.force(t,'d_'+p); dF=(f['cp'][:,None]*q*S+f['tau']*A[:,None])/q*2*1e4     # cm2 per face, both halves
            up=fc[:,2]>0
            rows.append(dict(Fx=dF[:,0].sum(),Fz=dF[:,2].sum(),Fy=dF[:,1].sum(),Fz_up=dF[up,2].sum(),Fz_low=dF[~up,2].sum(),
                             Mx_z=(fc[:,0]*dF[:,2]).sum(),Mz_x=(fc[:,2]*dF[:,0]).sum()))
        out[p]=rows
    json.dump(out,open('resd/s_%s_a%+g.json'%(name,alpha),'w'),default=float); os.system('rm -rf %s/constant/polyMesh %s/[1-9]*'%(case,case)); return out
if __name__=='__main__':
    c=sys.argv[1]
    if c=='mesh': mesh(sys.argv[2])
    elif c=='solve': print(json.dumps(solve(sys.argv[2],float(sys.argv[3])))[:600])

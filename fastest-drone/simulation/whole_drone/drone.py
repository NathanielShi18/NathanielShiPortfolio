"""Whole-drone quarter model: body + one X-arm + one rear-facing motor pod, meshed with snappyHexMesh, solved with simpleFoam (wall functions)."""
import numpy as np,os,re,subprocess,json,sys,time
from body import profile
mm=1e-3; ENV=dict(os.environ,WM_PROJECT_DIR='/usr/share/openfoam'); V=194.444; NU=1.46e-5
XM=.300; RM=.095            # motor position along and off the body axis, fixed for every sweep
def tri_grid(S,cu=False,cv=False):  # S[nu,nv,3] -> triangles
    a,b,c,d=S[:-1,:-1],S[1:,:-1],S[1:,1:],S[:-1,1:]; T=np.r_[np.stack([a,b,c],2).reshape(-1,3,3),np.stack([a,c,d],2).reshape(-1,3,3)]
    ar=np.linalg.norm(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]),axis=1); return T[ar>1e-14]
def stl(f,T,n):
    N=np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]); N/=np.linalg.norm(N,axis=1)[:,None]
    with open(f,'w') as o:
        o.write('solid %s\n'%n)
        for t,q in zip(T,N): o.write('facet normal %g %g %g\nouter loop\n'%tuple(q)+''.join('vertex %.9g %.9g %.9g\n'%tuple(v) for v in t)+'endloop\nendfacet\n')
        o.write('endsolid %s\n'%n)
def rev(prm,nphi,ds):
    x,r,_=profile(**prm); s=np.r_[0,np.cumsum(np.hypot(np.diff(x),np.diff(r)))]; k,ix=np.unique(s,return_index=True)
    si=np.unique(np.r_[np.linspace(0,min(.02,s[-1]/3),25),np.arange(0,s[-1],ds),s[-1]-np.linspace(0,min(.02,s[-1]/3),25)]); x,r=np.interp(si,k,x[ix]),np.interp(si,k,r[ix]); r[0]=r[-1]=0
    p=np.linspace(0,2*np.pi,nphi+1); return np.stack([np.repeat(x[:,None],nphi+1,1),r[:,None]*np.cos(p),r[:,None]*np.sin(p)],-1)
def naca(c,t,n=50):
    b=np.linspace(0,np.pi,n); x=(1-np.cos(b))/2; y=5*t/c*(.2969*np.sqrt(x)-.126*x-.3516*x**2+.2843*x**3-.1036*x**4); 
    return np.r_[np.c_[x[::-1],y[::-1]],np.c_[x[1:],-y[1:]]]*c-[.4*c,0]
BODY=dict(kind='std',L=.55,D=.067,nose=50/550,tail=120/550); POD=dict(kind='std',L=.122,D=.038,nose=45/122,tail=35/122)
def arm(sweep,c=32*mm,t=8*mm):
    """constant section normal to the arm; +sweep = swept back (root ahead of motor), - = swept forward"""
    L=np.radians(sweep); er=np.array([0,1,1])/np.sqrt(2); en=np.array([0,-1,1])/np.sqrt(2); ex=np.array([1.,0,0])
    d=np.sin(L)*ex+np.cos(L)*er; cdir=np.cos(L)*ex-np.sin(L)*er     # along arm, along chord
    tip=XM*ex+RM*er; Ls=RM/np.cos(L); A=naca(c,t)
    if abs(sweep)>50: Ls=(RM-12*mm)/np.cos(L)      # stop inside the body
    s=np.linspace(-Ls,0,60); S=tip+s[:,None,None]*d+(A[:,0][:,None]*cdir+A[:,1][:,None]*en)[None]
    T=tri_grid(S); 
    for e in(0,-1):
        q=S[e]; m=q.mean(0); T=np.r_[T,np.stack([np.broadcast_to(m,q[1:].shape),q[1:],q[:-1]],1)]
    return T,S
def H(c,o): return 'FoamFile{version 2.0;format ascii;class %s;object %s;}\n'%(c,o)
def build(case,sweep,parts=('body','pod','arm'),body=BODY,pod=POD,n=400,lev=0,cad=None):
    for d in('constant/triSurface','system','0'): os.makedirs(case+'/'+d,exist_ok=True)
    W=lambda f,c,s: open(case+'/'+f,'w').write(H(c,os.path.basename(f))+(re.sub(r'([A-Za-z])\(',r'\1 (',s) if 'MeshDict' in f else s))
    tri=case+'/constant/triSurface/'
    if cad:
        import shutil; shutil.copy(cad,tri+'d.stl')
    elif 'body' in parts: stl(tri+'body.stl',tri_grid(rev(body,144,4*mm)),'body')
    if 'pod' in parts and not cad:
        P=rev(pod,96,2*mm); P[...,0]+=XM-(pod['nose']*pod['L']+21*mm); P[...,1:]+=RM/np.sqrt(2); stl(tri+'pod.stl',tri_grid(P),'pod')
    if 'arm' in parts and not cad: stl(tri+'arm.stl',arm(sweep)[0],'arm')
    B=.04
    W('system/blockMeshDict','dictionary','scale 1;vertices((-1.2 0 0)(2.8 0 0)(2.8 1.2 0)(-1.2 1.2 0)(-1.2 0 1.2)(2.8 0 1.2)(2.8 1.2 1.2)(-1.2 1.2 1.2));blocks(hex(0 1 2 3 4 5 6 7)(%d 30 30) simpleGrading(1 1 1));edges();boundary(inlet{type patch;faces((0 4 7 3));} outlet{type patch;faces((1 2 6 5));} side{type patch;faces((3 7 6 2)(4 5 6 7));} symY{type symmetryPlane;faces((0 1 5 4));} symZ{type symmetryPlane;faces((0 3 2 1));});'%round(4/B))
    lv={'body':4,'pod':5,'arm':6,'fin':5}
    geo=''.join('%s.stl{type triSurfaceMesh;name %s;}'%(p,p) for p in parts) if not cad else 'd.stl{type triSurfaceMesh;name d;regions{%s}}'%''.join('%s{name d_%s;}'%(p,p) for p in parts)
    W('system/snappyHexMeshDict','dictionary','castellatedMesh true;snap true;addLayers true;geometry{%s near{type searchableBox;min(-.05 0 0);max(.66 .125 .125);} wide{type searchableBox;min(-.15 0 0);max(.95 .2 .2);} arb{type searchableBox;min(%g .018 .018);max(%g .09 .09);}}'%(geo,.15,.47)+
     'castellatedMeshControls{maxLocalCells 3000000;maxGlobalCells 4000000;minRefinementCells 0;nCellsBetweenLevels 2;features();refinementSurfaces{'+(''.join('%s{level(%d %d);}'%(p,lv[p]+lev,lv[p]+lev) for p in parts) if not cad else 'd{level(4 4);regions{'+''.join('%s{level(%d %d);}'%(p,lv[p]+lev,lv[p]+lev) for p in parts)+'}}')+'}resolveFeatureAngle 30;refinementRegions{near{mode inside;levels((1e15 3));} wide{mode inside;levels((1e15 2));}}locationInMesh(-.8013 .5017 .5023);allowFreeStandingZoneFaces true;}'
     'snapControls{nSmoothPatch 3;tolerance 2;nSolveIter 40;nRelaxIter 5;nFeatureSnapIter 0;}'
     'addLayersControls{relativeSizes false;layers{'+''.join(('d_' if cad else '')+'%s{nSurfaceLayers %d;}'%(p,k) for p,k in(('body',5),('pod',4),('arm',3),('fin',3)) if p in parts)+'}expansionRatio 1.35;firstLayerThickness 1.4e-4;minThickness 5e-5;nGrow 0;featureAngle 130;nRelaxIter 5;nSmoothSurfaceNormals 1;nSmoothNormals 3;nSmoothThickness 10;maxFaceThicknessRatio .6;maxThicknessToMedialRatio .4;minMedianAxisAngle 90;nBufferCellsNoExtrude 0;nLayerIter 40;}'
     'meshQualityControls{maxNonOrtho 65;maxBoundarySkewness 20;maxInternalSkewness 4;maxConcave 80;minVol 1e-15;minTetQuality 1e-20;minArea -1;minTwist .02;minDeterminant .001;minFaceWeight .05;minVolRatio .01;minTriangleTwist -1;nSmoothScale 4;errorReduction .75;}writeFlags();mergeTolerance 1e-6;')
    W('system/controlDict','dictionary','application simpleFoam;startFrom latestTime;startTime 0;stopAt endTime;endTime %d;deltaT 1;writeControl timeStep;writeInterval %d;purgeWrite 0;writeFormat ascii;writePrecision 8;timePrecision 6;runTimeModifiable no;'%(n,n//4))
    W('system/fvSchemes','dictionary','ddtSchemes{default steadyState;}gradSchemes{default cellLimited Gauss linear 1;grad(p) Gauss linear;}divSchemes{default none;div(phi,U) bounded Gauss linearUpwind grad(U);div(phi,k) bounded Gauss limitedLinear 1;div(phi,omega) bounded Gauss limitedLinear 1;div((nuEff*dev2(T(grad(U))))) Gauss linear;}laplacianSchemes{default Gauss linear limited .5;}interpolationSchemes{default linear;}snGradSchemes{default limited .5;}wallDist{method meshWave;}')
    W('system/fvSolution','dictionary','solvers{p{solver GAMG;smoother DICGaussSeidel;tolerance 1e-9;relTol .05;maxIter 60;}Phi{solver GAMG;smoother GaussSeidel;tolerance 1e-8;relTol .01;}"(U|k|omega)"{solver smoothSolver;smoother symGaussSeidel;tolerance 1e-10;relTol .1;}}SIMPLE{consistent no;nNonOrthogonalCorrectors 0;}potentialFlow{nNonOrthogonalCorrectors 5;}relaxationFactors{equations{U .7;k .6;omega .6;}fields{p .3;}}')
    W('constant/transportProperties','dictionary','transportModel Newtonian;nu %g;'%NU); W('constant/turbulenceProperties','dictionary','simulationType RAS;RAS{RASModel kOmegaSST;turbulence on;printCoeffs off;}')
    k=1.5*(.002*V)**2; om=k/(2*NU); wl='"(%s)"'%'|'.join(('d_' if cad else '')+p for p in parts); sy='symY{type symmetryPlane;}symZ{type symmetryPlane;}'
    def F(nm,dim,ini,far,wall,c='volScalarField'): W('0/'+nm,c,'dimensions %s;internalField uniform %s;boundaryField{inlet{%s}outlet{%s}side{%s}%s{%s}%s}'%((dim,ini)+far+(wl,wall,sy)))
    u='(%g 0 0)'%V; F('U','[0 1 -1 0 0 0 0]',u,('type fixedValue;value uniform %s;'%u,'type inletOutlet;inletValue uniform (0 0 0);value uniform %s;'%u,'type slip;'),'type noSlip;','volVectorField'); F('p','[0 2 -2 0 0 0 0]',0,('type zeroGradient;','type fixedValue;value uniform 0;','type zeroGradient;'),'type zeroGradient;')
    io=lambda v:('type fixedValue;value uniform %g;'%v,'type inletOutlet;inletValue uniform %g;value uniform %g;'%(v,v),'type zeroGradient;'); F('k','[0 2 -2 0 0 0 0]',k,io(k),'type kqRWallFunction;value uniform %g;'%k); F('omega','[0 0 -1 0 0 0 0]',om,io(om),'type omegaWallFunction;value uniform %g;'%om); F('nut','[0 2 -1 0 0 0 0]',2*NU,('type calculated;value uniform 0;',)*3,'type nutUSpaldingWallFunction;value uniform 0;')
def sh(case,*cmd):
    with open(case+'/log','a') as f: return subprocess.run(list(cmd)+['-case',case],stdout=f,stderr=f,env=ENV).returncode
def body_(f):  t=open(f).read(); return t
def flist(t,vec):
    a=t.index('(\n',t.index('List<')); b=t.index('\n)',a); return np.array(t[a+1:b].replace('(',' ').replace(')',' ').split(),float).reshape((-1,3) if vec else -1)
class Mesh:
    def __init__(o,case):
        m=case+'/constant/polyMesh/'; o.case=case; bd=open(m+'boundary').read(); o.pt={n:(int(a),int(b)) for n,a,b in re.findall(r'(\w+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);',bd)}
        g=lambda f:open(m+f).read(); t=g('points'); a=t.index('\n(\n'); P=np.array(t[a+3:t.rindex('\n)')].replace('(',' ').replace(')',' ').split(),float).reshape(-1,3); o.P=P
        t=g('faces'); a=t.index('\n(\n'); F=[np.array(x.split(),int) for x in re.findall(r'\d+\s*\(([^()]*)\)',t[a+3:t.rindex('\n)')])]; o.F=F
        gi=lambda f:(lambda t:np.array(t[t.index('\n(\n')+3:t.rindex('\n)')].split(),int))(g(f)); o.own,o.nb=gi('owner'),gi('neighbour'); o.n=o.own.max()+1
        fc=np.array([P[f].mean(0) for f in F]); o.fc=fc; C=np.zeros((o.n,3)); w=np.zeros(o.n); np.add.at(C,o.own,fc); np.add.at(w,o.own,1); np.add.at(C,o.nb,fc[:len(o.nb)]); np.add.at(w,o.nb,1); o.C=C/w[:,None]
    def patch(o,p):
        n,s=o.pt[p]; S=np.array([sum(np.cross(o.P[f[a]]-o.P[f[0]],o.P[f[a+1]]-o.P[f[0]]) for a in range(1,len(f)-1))/2 for f in o.F[s:s+n]]); A=np.linalg.norm(S,axis=1); return S,A,S/A[:,None],o.own[s:s+n],o.fc[s:s+n]
    def force(o,time,p,cache={}):
        k=(o.case,p); cache.setdefault(k,o.patch(p)); S,A,n,ow,fc=cache[k]; d=o.case+'/%d/'%time; pr=flist(open(d+'p').read(),0)[ow]; U=flist(open(d+'U').read(),1)[ow]; t=open(d+'nut').read(); i=t.index('    '+p+'\n') if '    '+p+'\n' in t else t.index('|'.join(o.parts)); i=t.index('value',i); nut=flist(t[i:],0) if 'nonuniform' in t[i:i+40] else 0.
        y=abs(((fc-o.C[ow])*n).sum(1)); Ut=U-(U*n).sum(1)[:,None]*n; tau=(NU+nut)[:,None]*Ut/y[:,None] if np.ndim(nut) else NU*Ut/y[:,None]; q=.5*V*V
        yp=np.sqrt(np.linalg.norm(tau,axis=1))*y/NU; return dict(Ap=(pr[:,None]*S).sum(0)[0]/q*4,Af=(tau[:,0]*A).sum()/q*4,area=A.sum()*4,yp=float(np.median(yp)),x=fc,cp=pr/q,tau=tau)
def solve(case,sweep,parts=('body','pod','arm'),n=400,remesh=True,**k):
    t0=time.time(); tm=0
    if remesh: os.system('rm -rf '+case)
    else: os.system('rm -rf %s/[1-9]* %s/log'%(case,case))
    build(case,sweep,parts,n=n,**k); 
    for c in([['blockMesh'],['snappyHexMesh','-overwrite']] if remesh else [])+[['simpleFoam']]:
        r=sh(case,*c); t1=time.time()
        if r: return dict(case=case,fail=c[0],log=open(case+'/log').read()[-600:])
        if c[0][0]=='s' and c[0][1]=='n': tm=t1-t0
    pf='d_' if k.get('cad') else ''
    m=Mesh(case); m.parts=[pf+p for p in parts]; ts=sorted(int(d) for d in os.listdir(case) if d.isdigit() and d!='0'); out=dict(case=case,sweep=sweep,cells=int(m.n),tmesh=tm,t=time.time()-t0)
    for p in parts: out[p]=[(lambda f:(f['Ap']*1e4,f['Af']*1e4,f['area']*1e4,f['yp']))(m.force(t,pf+p)) for t in ts]
    out['tot']=[sum(out[p][i][0]+out[p][i][1] for p in parts) for i in range(len(ts))]; return out
def cadcase(name,parts=('body','pod','arm'),n=300,tag=''):
    import cadstl
    res='resd/%s%s.json'%(name,tag)
    if os.path.exists(res): return name,'cached'
    try: os.mkdir('resd/%s%s.lock'%(name,tag))
    except FileExistsError: return name,'locked'
    os.makedirs('runsd',exist_ok=True); tmp='runsd/%s%s.stl'%(name,tag); cadstl.convert(os.environ.get('CADDIR','cad')+'/%s.stl'%name,tmp,parts)
    o=solve('runsd/'+name+tag,0,parts,n=n,cad=tmp); o['name']=name; json.dump(o,open(res,'w'),default=float)
    if 'fail' in o: return name,'FAILED',o['log'][-300:]
    os.system('rm -rf runsd/%s%s/constant/polyMesh runsd/%s%s/[1-3]*'%(name,tag,name,tag)) if '--keep' not in sys.argv else 0
    return name,'cells %d  tot %s  parts %s  %.0fs'%(o['cells'],[round(v,3) for v in o['tot']],{p:[round(o[p][-1][0],3),round(o[p][-1][1],3),round(o[p][-1][3])] for p in parts},o['t'])
if __name__=='__main__':
    os.makedirs('resd',exist_ok=True)
    for nm in sys.argv[1:]:
        if nm.startswith('--'): continue
        print(*(cadcase(nm[1:],('body','pod','arm','fin'),tag='_fin') if nm[0]=='+' else cadcase(nm)),flush=True)

"""Junction case: quarter model, snappyHexMesh, simpleFoam kOmegaSST wall functions. python3 run.py name 'spec-json|none' [lev=0] [n=400] [aoa=0]"""
import numpy as np,os,re,subprocess,json,sys,time,gen
ENV=dict(os.environ,WM_PROJECT_DIR='/usr/share/openfoam'); V=194.444; NU=1.46e-5
PARTS=('body','bodyj','armroot','armout','pod')
def H(c,o): return 'FoamFile{version 2.0;format ascii;class %s;object %s;}\n'%(c,o)
def build(case,spec,n=400,lev=0,layers=True,B=.04,aoa=None):
    for d in('constant/triSurface','system','0'): os.makedirs(case+'/'+d,exist_ok=True)
    W=lambda f,c,s: open(case+'/'+f,'w').write(H(c,os.path.basename(f))+(re.sub(r'([A-Za-z])\(',r'\1 (',s) if 'MeshDict' in f else s))
    gen.write(case+'/constant/triSurface/d.stl',spec,mirror=aoa is not None)
    W('system/blockMeshDict','dictionary','scale 1;vertices((-1.2 0 0)(2.8 0 0)(2.8 1.2 0)(-1.2 1.2 0)(-1.2 0 1.2)(2.8 0 1.2)(2.8 1.2 1.2)(-1.2 1.2 1.2));blocks(hex(0 1 2 3 4 5 6 7)(%d %d %d) simpleGrading(1 1 1));edges();boundary(inlet{type patch;faces((0 4 7 3));} outlet{type patch;faces((1 2 6 5));} side{type patch;faces((3 7 6 2)(4 5 6 7));} symY{type symmetryPlane;faces((0 1 5 4));} symZ{type symmetryPlane;faces((0 3 2 1));});'%(round(4/B),round(1.2/B),round(1.2/B)))
    if aoa is not None: W('system/blockMeshDict','dictionary','scale 1;vertices((-1.2 0 -1.2)(2.8 0 -1.2)(2.8 1.2 -1.2)(-1.2 1.2 -1.2)(-1.2 0 1.2)(2.8 0 1.2)(2.8 1.2 1.2)(-1.2 1.2 1.2));blocks(hex(0 1 2 3 4 5 6 7)(%d %d %d) simpleGrading(1 1 1));edges();boundary(inlet{type patch;faces((0 4 7 3));} outlet{type patch;faces((1 2 6 5));} side{type patch;faces((3 7 6 2)(4 5 6 7)(0 3 2 1));} symY{type symmetryPlane;faces((0 1 5 4));});'%(round(4/B),round(1.2/B),round(2.4/B)))
    lv=dict(body=4,bodyj=7+lev,armroot=7+lev,armout=6,pod=5); j=7+lev
    SN=('castellatedMesh true;snap true;addLayers %s;geometry{d.stl{type triSurfaceMesh;name d;regions{%s}} near{type searchableBox;min(-.47 0 0);max(.25 .125 .125);} wide{type searchableBox;min(-.6 0 0);max(.6 .2 .2);} jb{type searchableBox;min(-.075 0 0);max(.085 .034 .034);}}'%('true' if layers else 'false',''.join('%s{name %s;}'%(p,p) for p in PARTS))+
     'castellatedMeshControls{maxLocalCells 6000000;maxGlobalCells 8000000;minRefinementCells 0;nCellsBetweenLevels 3;features();refinementSurfaces{d{level(4 4);regions{'+''.join('%s{level(%d %d);}'%(p,lv[p],lv[p]) for p in PARTS)+'}}}resolveFeatureAngle 30;refinementRegions{near{mode inside;levels((1e15 3));} wide{mode inside;levels((1e15 2));} jb{mode inside;levels((1e15 5));} d{mode distance;levels((%g %d)(%g %d));}}locationInMesh(-.8013 .5017 .5023);allowFreeStandingZoneFaces true;}'%(1e-9,4,2e-9,4)+
     'snapControls{nSmoothPatch 3;tolerance 2;nSolveIter 40;nRelaxIter 5;nFeatureSnapIter 0;}'
     'addLayersControls{relativeSizes true;layers{"(body|bodyj|armroot|armout|pod)"{nSurfaceLayers 3;}}expansionRatio 1.3;finalLayerThickness .55;minThickness .1;nGrow 0;featureAngle 130;nRelaxIter 5;nSmoothSurfaceNormals 1;nSmoothNormals 3;nSmoothThickness 10;maxFaceThicknessRatio .6;maxThicknessToMedialRatio .4;minMedianAxisAngle 90;nBufferCellsNoExtrude 0;nLayerIter 40;}'
     'meshQualityControls{maxNonOrtho 65;maxBoundarySkewness 20;maxInternalSkewness 4;maxConcave 80;minVol 1e-18;minTetQuality 1e-20;minArea -1;minTwist .02;minDeterminant .001;minFaceWeight .05;minVolRatio .01;minTriangleTwist -1;nSmoothScale 4;errorReduction .75;}writeFlags();mergeTolerance 1e-6;')
    if aoa is not None: SN=SN.replace('min(-.47 0 0)','min(-.47 0 -.125)').replace('min(-.6 0 0)','min(-.6 0 -.2)').replace('min(-.075 0 0)','min(-.075 0 -.034)')
    W('system/snappyHexMeshDict','dictionary',SN)
    W('system/controlDict','dictionary','application simpleFoam;startFrom latestTime;startTime 0;stopAt endTime;endTime %d;deltaT 1;writeControl timeStep;writeInterval %d;purgeWrite 0;writeFormat ascii;writePrecision 8;timePrecision 6;runTimeModifiable no;'%(n,50))
    W('system/fvSchemes','dictionary','ddtSchemes{default steadyState;}gradSchemes{default cellLimited Gauss linear 1;grad(p) Gauss linear;}divSchemes{default none;div(phi,U) bounded Gauss linearUpwind grad(U);div(phi,k) bounded Gauss limitedLinear 1;div(phi,omega) bounded Gauss limitedLinear 1;div((nuEff*dev2(T(grad(U))))) Gauss linear;}laplacianSchemes{default Gauss linear limited .5;}interpolationSchemes{default linear;}snGradSchemes{default limited .5;}wallDist{method meshWave;}')
    W('system/fvSolution','dictionary','solvers{p{solver GAMG;smoother DICGaussSeidel;tolerance 1e-9;relTol .05;maxIter 60;}"(U|k|omega)"{solver smoothSolver;smoother symGaussSeidel;tolerance 1e-10;relTol .1;}}SIMPLE{consistent no;nNonOrthogonalCorrectors 0;}relaxationFactors{equations{U .7;k .6;omega .6;}fields{p .3;}}')
    W('constant/transportProperties','dictionary','transportModel Newtonian;nu %g;'%NU); W('constant/turbulenceProperties','dictionary','simulationType RAS;RAS{RASModel kOmegaSST;turbulence on;printCoeffs off;}')
    k=1.5*(.002*V)**2; om=k/(2*NU); wl='"(%s)"'%'|'.join(PARTS); sy='symY{type symmetryPlane;}'+('symZ{type symmetryPlane;}' if aoa is None else '')
    a=np.radians(aoa or 0); uv='(%.5f 0 %.5f)'%(V*np.cos(a),V*np.sin(a))
    def F(nm,dim,ini,far,wall,c='volScalarField'): W('0/'+nm,c,'dimensions %s;internalField uniform %s;boundaryField{inlet{%s}outlet{%s}side{%s}%s{%s}%s}'%((dim,ini)+far+(wl,wall,sy)))
    u=uv; F('U','[0 1 -1 0 0 0 0]',u,('type fixedValue;value uniform %s;'%u,'type inletOutlet;inletValue uniform (0 0 0);value uniform %s;'%u,'type slip;' if aoa is None else 'type freestreamVelocity;freestreamValue uniform %s;value uniform %s;'%(u,u)),'type noSlip;','volVectorField'); F('p','[0 2 -2 0 0 0 0]',0,('type zeroGradient;','type fixedValue;value uniform 0;','type zeroGradient;' if aoa is None else 'type freestreamPressure;freestreamValue uniform 0;value uniform 0;'),'type zeroGradient;')
    io=lambda v:('type fixedValue;value uniform %g;'%v,'type inletOutlet;inletValue uniform %g;value uniform %g;'%(v,v),'type zeroGradient;' if aoa is None else 'type inletOutlet;inletValue uniform %g;value uniform %g;'%(v,v)); F('k','[0 2 -2 0 0 0 0]',k,io(k),'type kqRWallFunction;value uniform %g;'%k); F('omega','[0 0 -1 0 0 0 0]',om,io(om),'type omegaWallFunction;value uniform %g;'%om); F('nut','[0 2 -1 0 0 0 0]',2*NU,('type calculated;value uniform 0;',)*3,'type nutUSpaldingWallFunction;value uniform 0;')
def sh(case,*cmd):
    with open(case+'/log.'+cmd[0],'a') as f: return subprocess.run(list(cmd)+['-case',case],stdout=f,stderr=f,env=ENV).returncode
if __name__=='__main__':
    name,spec=sys.argv[1],sys.argv[2]; kw=dict(a.split('=') for a in sys.argv[3:]); spec=None if spec=='none' else json.loads(spec)
    case='runs/'+name; os.makedirs('runs',exist_ok=True); os.system('rm -rf '+case); t0=time.time()
    build(case,spec,n=int(kw.get('n',400)),lev=int(kw.get('lev',0)),layers=kw.get('layers','1')=='1',aoa=float(kw['aoa']) if 'aoa' in kw else None)
    json.dump(dict(spec=spec,kw=kw),open(case+'/spec.json','w'))
    for c in (['blockMesh'],['snappyHexMesh','-overwrite'])+(() if kw.get('mesh') else (['simpleFoam'],)):
        if sh(case,*c): print(name,'FAILED',c[0]); sys.exit(1)
        print(name,c[0],round(time.time()-t0),flush=True)

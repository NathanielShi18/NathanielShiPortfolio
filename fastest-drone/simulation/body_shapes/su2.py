import os,subprocess,numpy as np,csv,re
from body import *
BIN=os.environ.get('SU2BIN','SU2_CFD')
def write2d(case,X,Y):
    nj,ni=X.shape[0]-1,X.shape[1]-1; I=np.arange((nj+1)*(ni+1)).reshape(nj+1,ni+1); os.makedirs(case,exist_ok=True)
    q=np.stack([I[:-1,:-1],I[:-1,1:],I[1:,1:],I[1:,:-1]],-1).reshape(-1,4)
    with open(case+'/m.su2','w') as f:
        f.write('NDIME= 2\nNELEM= %d\n'%len(q)); f.write('\n'.join('9 %d %d %d %d'%tuple(e) for e in q))
        f.write('\nNPOIN= %d\n'%I.size); f.write('\n'.join('%.15g %.15g'%p for p in zip(X.ravel(),Y.ravel())))
        M={'body':(I[0,:-1],I[0,1:]),'far':(I[-1,:-1],I[-1,1:]),'axis':(np.r_[I[:-1,0],I[:-1,-1]],np.r_[I[1:,0],I[1:,-1]])}
        f.write('\nNMARK= 3\n')
        for k,(a,b) in M.items(): f.write('MARKER_TAG= %s\nMARKER_ELEMS= %d\n'%(k,len(a))+''.join('3 %d %d\n'%z for z in zip(a,b)))
def cfg(case,V,Re,L,n=3000,axi=True,cfl=5,cflmax=1000,Tu=.002,mutr=2.,T=288.15,lm=False,aoa=0,extra='',sym='axis',conv='ROE',sub={}):
    M=V/np.sqrt(1.4*287.058*T)
    open(case+'/c.cfg','w').write(f'''SOLVER= RANS
KIND_TURB_MODEL= SST
SST_OPTIONS= V2003m
KIND_TRANS_MODEL= {'LM' if lm else 'NONE'}
AXISYMMETRIC= {'YES' if axi else 'NO'}
MACH_NUMBER= {M}
AOA= {aoa}
FREESTREAM_TEMPERATURE= {T}
REYNOLDS_NUMBER= {Re}
REYNOLDS_LENGTH= {L}
FREESTREAM_TURBULENCEINTENSITY= {Tu}
FREESTREAM_TURB2LAMVISCRATIO= {mutr}
REF_AREA= 1.0
REF_LENGTH= 1.0
REF_DIMENSIONALIZATION= FREESTREAM_VEL_EQ_ONE
MARKER_HEATFLUX= ( body, 0.0 )
MARKER_FAR= ( far )
MARKER_SYM= ( {sym} )
MARKER_PLOTTING= ( body )
MARKER_MONITORING= ( body )
NUM_METHOD_GRAD= GREEN_GAUSS
CONV_NUM_METHOD_FLOW= {conv}
JST_SENSOR_COEFF= ( 0.5, 0.01 )
MUSCL_FLOW= YES
SLOPE_LIMITER_FLOW= {'VENKATAKRISHNAN_WANG'}
CONV_NUM_METHOD_TURB= SCALAR_UPWIND
MUSCL_TURB= NO
TIME_DISCRE_FLOW= EULER_IMPLICIT
TIME_DISCRE_TURB= EULER_IMPLICIT
CFL_NUMBER= {cfl}
CFL_ADAPT= YES
CFL_ADAPT_PARAM= ( 0.5, 1.1, 5.0, {cflmax}, 0.001 )
CFL_REDUCTION_TURB= 1.0
LINEAR_SOLVER= FGMRES
LINEAR_SOLVER_PREC= ILU
LINEAR_SOLVER_ERROR= 0.05
LINEAR_SOLVER_ITER= 10
ITER= {n}
CONV_FIELD= DRAG
CONV_STARTITER= 300
CONV_CAUCHY_ELEMS= 200
CONV_CAUCHY_EPS= 2E-9
MESH_FILENAME= m.su2
MESH_FORMAT= SU2
OUTPUT_FILES= ( RESTART_ASCII, SURFACE_CSV )
OUTPUT_WRT_FREQ= 100000
RESTART_FILENAME= flow
SURFACE_FILENAME= surf
CONV_FILENAME= hist
WRT_RESTART_COMPACT= NO
VOLUME_OUTPUT= ( COORDINATES, SOLUTION, PRIMITIVE )
HISTORY_OUTPUT= ( ITER, RMS_RES, AERO_COEFF, CFL_NUMBER )
SCREEN_OUTPUT= ( INNER_ITER, RMS_DENSITY, RMS_TKE, DRAG, AVG_CFL )
SCREEN_WRT_FREQ_INNER= 50
{extra}
''')
def run(case,threads=1):
    e=dict(os.environ,OMP_NUM_THREADS=str(threads))
    with open(case+'/log','w') as f: return subprocess.run([BIN,'-t',str(threads),'c.cfg'] if threads>1 else [BIN,'c.cfg'],cwd=case,stdout=f,stderr=f,env=e).returncode
def hist(case):
    R=list(csv.reader(open(case+'/hist.csv'))); h=[x.strip().strip('"') for x in R[0]]; return h,np.array([[float(v) for v in r] for r in R[1:]])
def surf(case):
    R=list(csv.reader(open(case+'/surf.csv'))); h=[x.strip().strip('"') for x in R[0]]; return h,np.array([[float(v) for v in r] for r in R[1:]])

_cfg=cfg
def cfg(case,*a,sub={},**k):
    _cfg(case,*a,**k); s=open(case+'/c.cfg').read()
    for x,y in sub.items(): s=re.sub(r'(?m)^%s=.*$'%x,'%s= %s'%(x,y),s) if re.search(r'(?m)^%s='%x,s) else s+'%s= %s\n'%(x,y)
    open(case+'/c.cfg','w').write(s)

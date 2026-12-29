"""Compressible whole-drone run (rhoSimpleFoam). python3 rho.py <cad name>. Restartable: reruns continue from the latest written time."""
import sys,os,shutil,subprocess,json,numpy as np,cadstl,drone
from drone import Mesh,flist
A=os.path.dirname(os.path.abspath(__file__))+'/../openfoam_case/'; CAD=os.environ.get('CADDIR','cad'); parts=('body','pod','arm')
LEV=int(os.environ.get('LEV',0)); WARM=LEV==1 or bool(os.environ.get('WARM')); TAG='_fine' if LEV==1 else ('_coarse' if LEV==-1 else ''); nm=sys.argv[1]; case='runsd/rho_'+nm+TAG; os.makedirs('runsd',exist_ok=True); os.makedirs('resd',exist_ok=True)
if not os.path.exists(case+'/constant/polyMesh/owner'):
    os.system('rm -rf '+case); tmp='runsd/rho_%s%s.stl'%(nm,TAG); (shutil.copy(os.environ['STL'],tmp) if os.environ.get('STL') else cadstl.convert(CAD+'/%s.stl'%nm,tmp,parts)); drone.build(case,0,parts,n=100 if WARM else 600,cad=tmp,lev=LEV)
    for c in(['blockMesh'],['snappyHexMesh','-overwrite']):
        if drone.sh(case,*c): sys.exit(nm+' FAILED '+c[0])
    if not WARM: shutil.rmtree(case+'/0'); shutil.copytree(A+'0',case+'/0')
    for f in(() if WARM else ('system/controlDict','system/fvSchemes','system/fvSolution','constant/thermophysicalProperties','constant/turbulenceProperties')): shutil.copy(A+f,case+'/'+f)
    os.remove(case+'/constant/transportProperties') if not WARM and os.path.exists(case+'/constant/transportProperties') else 0
def warm():
    """fine mesh: the audit settings diverge from a uniform field, so start from 100 incompressible simpleFoam iterations on the same mesh"""
    import re
    if drone.sh(case,'simpleFoam'): sys.exit(nm+' FAILED simpleFoam warm start')
    for d in('25','50','75'): shutil.rmtree(case+'/'+d,ignore_errors=True)
    d=case+'/100/'; pk=flist(open(d+'p').read(),0); ref=open(A+'0/p').read(); bf=ref[ref.index('boundaryField'):]
    open(d+'p','w').write(ref[:ref.index('internalField')]+'internalField nonuniform List<scalar> %d\n(\n'%len(pk)+'\n'.join('%.8g'%v for v in 101325+1.2250*pk)+'\n)\n;\n'+bf)
    for f in('T','alphat'): shutil.copy(A+'0/'+f,d+f)
    for f in os.listdir(d):
        if f not in('U','p','T','alphat','k','omega','nut'): (shutil.rmtree if os.path.isdir(d+f) else os.remove)(d+f)
    shutil.rmtree(case+'/0'); shutil.copytree(A+'0',case+'/0')
    for f in('system/fvSchemes','system/fvSolution','constant/thermophysicalProperties','constant/turbulenceProperties'): shutil.copy(A+f,case+'/'+f)
    if os.path.exists(case+'/constant/transportProperties'): os.remove(case+'/constant/transportProperties')
    open(case+'/system/controlDict','w').write(open(A+'system/controlDict').read().replace('endTime 600','endTime %d'%END))
END=500 if LEV==1 else 600
if not os.path.isdir(case+'/%d'%END) and not os.environ.get('POST'):
    if WARM and not os.path.exists(case+'/constant/thermophysicalProperties'): warm()
    if drone.sh(case,'rhoSimpleFoam'): sys.exit(nm+' FAILED rhoSimpleFoam')
m=Mesh(case); V=194.444; pinf=101325.; Tinf=288.15; R=8314.46/28.96; q=.5*pinf/(R*Tinf)*V*V; mu=1.79e-5; o=dict(name=nm,cells=int(m.n),times=[],tot=[],maxMach=[],**{p:[] for p in parts})
for t in sorted(int(d) for d in os.listdir(case) if d.isdigit() and d!='0' and not(WARM and d=='100')):
    d=case+'/%d/'%t; Pa=flist(open(d+'p').read(),0); Ua=flist(open(d+'U').read(),1); Ta=flist(open(d+'T').read(),0); s_=open(d+'nut').read(); tot=0
    for p in parts:
        S,Ar,n,ow,fc=m.patch('d_'+p); j=s_.index('value',s_.index('    d_'+p+'\n')); nut=flist(s_[j:],0); P=Pa[ow]; U=Ua[ow]; rho=P/(R*Ta[ow]); y=abs(((fc-m.C[ow])*n).sum(1)); Ut=U-(U*n).sum(1)[:,None]*n; tau=(mu+rho*nut)[:,None]*Ut/y[:,None]
        Ap=((P-pinf)[:,None]*S).sum(0)[0]/q*4e4; Af=(tau[:,0]*Ar).sum()/q*4e4; tot+=Ap+Af; o[p].append((Ap,Af,Ar.sum()*4e4))
    o['times'].append(t); o['tot'].append(tot); o['maxMach'].append(float((np.linalg.norm(Ua,axis=1)/np.sqrt(1.4*R*Ta)).max()))
json.dump(o,open('resd/rho_%s%s.json'%(nm,TAG),'w'),default=float)
print(nm+TAG,'total %.2f'%o['tot'][-1],{p:round(o[p][-1][0]+o[p][-1][1],2) for p in parts},'hist',[round(v,2) for v in o['tot']],'maxMach %.2f'%o['maxMach'][-1],flush=True)

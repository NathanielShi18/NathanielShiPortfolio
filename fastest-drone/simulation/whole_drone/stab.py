"""No-fin stability check of a parametric case (half model, airflow tilted +2/-2 deg, incompressible).
python3 stab.py mesh <case> ; python3 stab.py solve <case> <alpha> ; python3 stab.py post <case> [cg_Z_mm]"""
import numpy as np,sys,os,json,param,half2,drone_h as D
def mesh(nm):
    p=dict(param.BASE,**param.CASES[nm]); dz=p['armz']; Zb,rb=param.body(p); mir=lambda t:t*np.array([1,-1,1.])
    pd=param.pod(p,dz+p['podz']); ar=param.arm(p,dz,0); P=dict(body=param.revolve(Zb,rb,(0,0),180),pod=np.r_[pd,mir(pd)],arm=np.r_[ar,mir(ar)]); case='runsd/m_'+nm; os.system('rm -rf '+case); os.makedirs('runsd',exist_ok=True); f=case+'.stl'
    with open(f,'w') as o:
        for k in('body','pod','arm'):
            t=P[k]; Q=np.stack([(420.-t[...,2])*1e-3,t[...,0]*1e-3,t[...,1]*1e-3],-1)[:,::-1]; Q=Q[Q[...,1].max(1)>-.004]; N=np.cross(Q[:,1]-Q[:,0],Q[:,2]-Q[:,0]); N/=np.maximum(np.linalg.norm(N,axis=1),1e-30)[:,None]
            o.write('solid %s\n'%k+''.join('facet normal %g %g %g\nouter loop\nvertex %.8g %.8g %.8g\nvertex %.8g %.8g %.8g\nvertex %.8g %.8g %.8g\nendloop\nendfacet\n'%(tuple(a)+tuple(q.ravel())) for q,a in zip(Q,N))+'endsolid %s\n'%k)
    D.build(case,0,('body','pod','arm'),n=300,cad=f)
    for c in(['blockMesh'],['snappyHexMesh','-overwrite']):
        if D.sh(case,*c): raise SystemExit('fail '+c[0])
def post(nm,cgz=136.):
    a=np.radians(2); p=json.load(open('resd/s_%s_a+2.json'%nm)); m=json.load(open('resd/s_%s_a-2.json'%nm)); dN=dM=0
    for k in('body','pod','arm'):
        P,M=p[k][-1],m[k][-1]; d=(P['Fz']-M['Fz'])/2; dN+=d; dM+=(P['Mx_z']-M['Mx_z'])/2-(P['Mz_x']-M['Mz_x'])/2; print('  %s dN %.2f cm2 per 2 deg at x=%.0f mm'%(k,d,((P['Mx_z']-M['Mx_z'])/2-(P['Mz_x']-M['Mz_x'])/2)/d*1e3))
    cp=dM/dN*1e3; o=dict(name=nm,N_per_2deg_cm2=dN,cp_x_mm=cp,cp_Z=420-cp,cg_Z=cgz,margin_mm=cp-(420-cgz)); print(nm,o); json.dump(o,open('resd/stab_%s.json'%nm,'w')); return o
if __name__=='__main__':
    c=sys.argv[1]
    if c=='mesh': mesh(sys.argv[2])
    elif c=='solve': print(json.dumps(half2.solve(sys.argv[2],float(sys.argv[3])))[:300])
    else: post(sys.argv[2],*(float(v) for v in sys.argv[3:]))

import subprocess, os, numpy as np, aerosandbox as asb, tempfile, re
RUN='run'
def coords(name, tau=None, n=161):
    if re.fullmatch(r'naca00\d\d', name):
        t=int(name[-2:])/100 if tau is None else tau
        b=(1-np.cos(np.linspace(0,np.pi,n)))/2
        y=5*t*(0.2969*np.sqrt(b)-0.1260*b-0.3516*b**2+0.2843*b**3-0.1036*b**4)  # closed TE
        x=np.r_[b[::-1],b[1:]]; yy=np.r_[y[::-1],-y[1:]]
        return np.c_[x,yy]
    af=asb.Airfoil(name).repanel(n_points_per_side=n)
    c=af.coordinates.copy()
    # symmetrise: thickness distribution only
    xs=(1-np.cos(np.linspace(0,np.pi,n)))/2
    th=af.local_thickness(xs)
    if tau is not None: th=th*tau/th.max()
    return np.c_[np.r_[xs[::-1],xs[1:]], np.r_[th[::-1]/2,-th[1:]/2]]
def run(c, Re, M, alphas, xtr=1.0, ncrit=9, visc=True, tag='a'):
    f=os.path.join(RUN,tag+'.dat'); p=os.path.join(RUN,tag+'.pol')
    np.savetxt(f,c,fmt='%.6f',header=tag,comments='')
    if os.path.exists(p): os.remove(p)
    cmd=f"LOAD {f}\nPANE\nOPER\n"
    if visc: cmd+=f"VISC {Re:.0f}\nVPAR\nN {ncrit}\nXTR {xtr} {xtr}\n\n"
    cmd+=f"MACH {M}\nITER 200\nCINC\nPACC\n{p}\n\n"
    for a in alphas: cmd+=f"ALFA {a}\n"
    cmd+="PACC\n\nQUIT\n"
    try: subprocess.run(['xfoil'],input=cmd,capture_output=True,text=True,timeout=60,env=dict(os.environ,DISPLAY=':99'))
    except subprocess.TimeoutExpired: return {}
    out={}
    if not os.path.exists(p): return out
    for l in open(p):
        s=l.split()
        try: v=[float(x) for x in s]
        except: continue
        if len(v)>=6: out[round(v[0],2)]=dict(cl=v[1],cd=v[2],cm=v[4],cpmin=v[5],xtr=v[6] if len(v)>6 else None)
    return out
def cpstar(M,g=1.4):
    return 2/(g*M*M)*(((2+(g-1)*M*M)/(g+1))**(g/(g-1))-1)
def mcrit(cp0):
    Ms=np.linspace(0.2,0.98,781)
    b=np.sqrt(1-Ms**2); den=b+Ms**2/(1+b)*cp0/2
    cp=np.where(den>0,cp0/np.where(den>0,den,1),-1e9)
    j=np.argmax(cp-cpstar(Ms)<0)
    return float(Ms[j])

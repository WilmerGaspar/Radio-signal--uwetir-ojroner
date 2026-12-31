"""Los dos estallidos raros medidos OTRA VEZ, con un programa que no usa nada de los demas (revision del 31 dic 2026).
Parte del archivo crudo de CHIME: 16 bandas de 25 MHz (no 8 de 50), la hora EXACTA de cada canal (los otros programas no la usan) y un pulso calculado con convolucion numerica (no con la formula).
Tambien mide la pieza patron y tres estallidos normales parecidos, y recorre la separacion del segundo pulso de FRB20200401B.
Uso: python3 aparte.py [carpeta]   (baja seis archivos .h5 de CHIME, unos 80 MB; escribe aparte.json)"""
import os; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json, subprocess, sys, warnings, h5py, numpy as np
from scipy.optimize import least_squares, nnls
from concurrent.futures import ProcessPoolExecutor
warnings.filterwarnings("ignore"); D = (sys.argv[1] if len(sys.argv) > 1 else "crudos").rstrip("/") + "/"
URL = "https://cadc-west-01.canfar.net/vault/files/AstroDataCitationDOI/CISTI.CANFAR/25.0066/data/dynamic_spectra/data/%s_stokesi_dynamic_spectrum.h5"

def carga(n, nb=16, nf=4):
    f=h5py.File(D+n+'.h5'); a=f.attrs; fr=f['index_map/freqs'][:]; d=np.where(f['flag'][:],f['data'][:],np.nan).astype(float); dt=a['res_time']*1e3; kc=float(a['dm_const']); dm=float(a['dm_incoherent']); dl=dm*kc*(fr**-2-a['ref_freq']**-2)
    t=(f['times'][:,0]-dl-a['center_time'])*1e3; ok=f['good_freq'][:]&(np.isfinite(d).mean(1)>.95)&np.isfinite(t); j=np.arange(d.shape[1]); y=np.nansum(np.where(ok[:,None],d/np.nanstd(d,1,keepdims=True),0),0); p=np.convolve(y,np.ones(5),'same').argmax()
    off=np.r_[0:max(p-15,20), min(p+70,len(j)-20):len(j)]; s=np.nanstd(d[:,off],1); m=np.nanmean(d[:,off],1); ok&=np.isfinite(s)&(s>0); s[~ok]=1; w=1/s**2; med=np.median(w[ok]); w=np.minimum(w,5*med); z=np.nan_to_num(d-m[:,None]); t0=t+j[0]*dt; fase=((t0-t0[ok].min())/dt)%1; B=[]
    for i in range(nb):
        for q in range(nf):
            k=ok&(fr>=400+i*400/nb)&(fr<400+(i+1)*400/nb)&(np.floor(fase*nf)==q)
            if k.sum()<15: continue
            Y=(w[k,None]*z[k]).sum(0)/w[k].sum(); e=Y[off].std(); T=np.average(t0[k],weights=w[k])+j*dt; B.append(dict(i=i,nu=np.average(fr[k],weights=w[k]),T=T,Y=(Y-Y[off].mean())/e))
    tp=t0[ok].mean()+p*dt
    for b in B: u=(b['T']>tp-20)&(b['T']<tp+60); b['T'],b['Y']=b['T'][u],b['Y'][u]
    return B,dt,dm,kc,tp
H=.04; G=np.arange(-30,110,H)
def caja(x,a):
    c=np.r_[0,np.cumsum(x)]*H; g=np.r_[G[0]-H/2,G+H/2]; return (np.interp(G+a/2,g,c)-np.interp(G-a/2,g,c))/a
def perfil(sig,tau,dt,borron):
    e=np.where(G>=0,np.exp(-np.clip(G,0,None)/tau),0.); e[np.abs(G)<H/2]=.5; L=int(np.ceil(6*4/H)); u=np.arange(-L,L+1)*H; k=np.exp(-.5*(u/np.hypot(sig,H/2))**2); k=k/k.sum(); g=np.convolve(e,k,'full')[len(k)//2:len(k)//2+len(G)]; return caja(caja(g,dt),max(borron,H))
def ajusta(B,dt,dm,kc,tp,modo,n=1,s0=7.4,a0=-3.):
    I=sorted({b['i'] for b in B}); N=len(I); nu=np.array([np.mean([b['nu'] for b in B if b['i']==i]) for i in I]); K=kc*1e3; lt=lambda q: q[3:3+N] if modo=='suelto' else q[3]+(q[4] if modo=='libre' else -4.)*np.log(nu/600); ne=N if modo=='suelto' else 2 if modo=='libre' else 1
    def f(q,todo=False):
        o=[]; l=lt(q); P=[perfil(np.clip(np.exp(q[1]),.02,4),np.clip(np.exp(v),.03,300),dt,2*K*dm*.0244140625/x**3) for v,x in zip(l,nu)]
        for b in B:
            k=I.index(b['i']); c=tp+q[0]+K*q[2]*(b['nu']**-2-600.**-2); A=[np.interp(b['T']-c,G,P[k])]
            if n==2: A.append(np.interp(b['T']-c-q[3+ne],G,P[k]))
            A=np.array(A+[np.ones(len(b['T']))]).T; o.append(b['Y']-A@np.linalg.lstsq(A,b['Y'],rcond=None)[0])
        return np.concatenate(o)
    best=None
    for d0,a0 in ((-3.,-3.),(-1.,-1.5)) if modo!='fijo' else ((-3.,-4.),(-1.,-4.)):
        for t0 in (2.,6.):
            x0=np.r_[d0,np.log(.6),0.,(np.log(t0)+a0*np.log(nu/600)) if modo=='suelto' else [np.log(t0),a0][:ne],[s0]*(n==2)]; q=least_squares(f,x0,x_scale=np.r_[1,.3,.05,np.full(ne,.3),[.5]*(n==2)],max_nfev=120,diff_step=1e-4)
            if best is None or q.cost<best.cost: best=q
    q=best; npar=len(q.x)+(n+1)*len(B); M=sum(len(b['Y']) for b in B); g=max(1,2*q.cost/(M-npar)); C=np.linalg.pinv(q.jac.T@q.jac)*g; r=dict(chi2=round(float(2*q.cost),1),gl=M-npar,ancho=round(float(np.exp(q.x[1])),2),dDM=round(float(q.x[2]),3))
    if n==2: r['sep']=round(float(q.x[-1]),2)
    if modo=='libre': r|=dict(alfa=round(float(q.x[4]),3),err=round(float(C[4,4]**.5),3),tau600=round(float(np.exp(q.x[3])),2))
    if modo=='suelto':
        S=C[3:3+N,3:3+N]; W=np.linalg.pinv(S); A=np.array([np.ones(N),np.log(nu/600)]).T; P=np.linalg.pinv(A.T@W@A); v=P@A.T@W@q.x[3:3+N]; res=q.x[3:3+N]-A@v; r|=dict(alfa=round(float(v[1]),3),err=round(float(P[1,1]**.5),3),chi2_recta=round(float(res@W@res),1),gl_recta=N-2,nu=nu.round().tolist(),eco=np.exp(q.x[3:3+N]).round(2).tolist())
    return r

def perfil_sep(a):
    """chi2 en funcion de la separacion, fija; exponente libre. comun=True: la misma proporcion en las fases de una banda y altura >= 0"""
    nb,nf,comun,s=a; B,dt,dm,kc,tp=carga('FRB20200401B',nb,nf); K=kc*1e3; I=sorted({b['i'] for b in B}); nu=np.array([np.mean([b['nu'] for b in B if b['i']==i]) for i in I])
    def f(q,todo=False):
        P=[perfil(np.clip(np.exp(q[1]),.02,4),np.clip(np.exp(q[3]+q[4]*np.log(x/600)),.03,300),dt,2*K*dm*.0244140625/x**3) for x in nu]; o=[]; R=[]
        for k,i in enumerate(I):
            L=[b for b in B if b['i']==i]; Y=np.concatenate([b['Y'] for b in L]); n=len(L); X=[]
            for j,b in enumerate(L):
                c=tp+q[0]+K*q[2]*(b['nu']**-2-600.**-2); u=np.interp(b['T']-c,G,P[k]); v=np.interp(b['T']-c-s,G,P[k]); X.append((u,v))
            if comun:   # altura comun a las fases (escalada por el ruido de cada fase seria mejor; las fases tienen casi el mismo numero de canales)
                A=np.array([np.concatenate([x[0] for x in X]),np.concatenate([x[1] for x in X])]+[np.concatenate([np.full(len(z['Y']),float(z is b)) for z in L]) for b in L]+[-np.concatenate([np.full(len(z['Y']),float(z is b)) for z in L]) for b in L]).T; w=nnls(A,Y)[0]; o.append(Y-A@w); R.append(w[1]/max(w[0],1e-9))
            else:
                for b,x in zip(L,X): A=np.array([x[0],x[1],np.ones(len(b['Y']))]).T; o.append(b['Y']-A@np.linalg.lstsq(A,b['Y'],rcond=None)[0])
        return (np.concatenate(o),R) if todo else np.concatenate(o)
    best=min((least_squares(f,[d0,np.log(.3),.027,np.log(2.2),-1.85],x_scale=[1,.3,.05,.3,.3],diff_step=1e-4,max_nfev=60) for d0 in(-2.3,-1.2)),key=lambda q:q.cost); e,R=f(best.x,True); return a,2*best.cost,float(best.x[4]),np.round(R,3).tolist()

def uno(a): n, modo, k = a; return a, ajusta(*carga(n), modo, k)

if __name__ == "__main__":
    A = "FRB20200401B"; T = [(n, m, k) for n, k in (("FRB20210922E", 1), (A, 1), (A, 2), ("FRB20210415C", 1), ("FRB20200710D", 1), ("FRB20191220C", 1), ("FRB20211219D", 1)) for m in ("libre", "fijo", "suelto")]; os.makedirs(D, exist_ok=True)
    for n in sorted({t[0] for t in T}):
        if not os.path.exists(D + n + ".h5"): subprocess.run(["curl", "-sSfL", "--retry", "3", "-m", "400", "-o", D + n + ".t", URL % n], check=True); os.replace(D + n + ".t", D + n + ".h5")
    V = ((8, 1, True), (8, 4, True), (16, 4, True), (16, 4, False)); Z = (6., 6.4, 6.7, 7., 7.2, 7.4, 7.6, 7.9, 8.4)
    with ProcessPoolExecutor(4) as X: R = [dict(nombre=a[0], modo=a[1], pulsos=a[2], **r) for a, r in X.map(uno, T)]; L = list(X.map(perfil_sep, [(*v, s) for v in V for s in Z]))
    S = [dict(bandas=v[0], fases=v[1], misma_altura_en_las_fases=v[2], separacion_ms=list(Z), chi2_sobre_el_minimo=[round(c - min(q[1] for q in L if q[0][:3] == v), 1) for a, c, *_ in L if a[:3] == v], alfa=round(min((q for q in L if q[0][:3] == v), key=lambda q: q[1])[2], 2)) for v in V]
    json.dump(dict(medidas=R, separacion=S), open("aparte.json", "w"), indent=0); [print(r["nombre"], r["pulsos"], r["modo"], {k: r[k] for k in ("chi2", "gl", "alfa", "err", "sep") if k in r}) for r in R]; [print(s) for s in S]

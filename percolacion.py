"""Percolacion: prende casillas de la mas brillante a la mas debil y mira cuando se juntan en una sola isla.
1) En el estallido FRB20190425A: con cuantas casillas prendidas un camino cruza de 400 a 800 MHz.
2) En los mapas de SPHEREx: si la luz de un atomo forma una isla mas grande que la que forma el ruido."""
import json, os, numpy as np, espectro as e
from scipy.ndimage import label, map_coordinates
D=e.D; n=len(D['I']); g=np.arange(-72,73,6.)       # segundos de arco: +x = este
XE,YN=np.meshgrid(g,g); K=len(g); C=np.full((n,K,K),np.nan); L=np.full((n,K,K),np.nan); A=np.full((n,K,K),np.nan); E=np.full((n,K,K),np.nan)
for i in range(n):
    inv=np.linalg.inv(D['cd'][i]*3600); dx=inv[0,0]*XE+inv[0,1]*YN; dy=inv[1,0]*XE+inv[1,1]*YN; x=D['px'][i]+dx; y=D['py'][i]+dy
    mal=(D['F'][i]&e.MALAS!=0)|~np.isfinite(D['I'][i]); I=np.where(mal,0,D['I'][i]).astype(float); co=[y.ravel(),x.ravel()]
    yy,xx=np.mgrid[:29,:29]; r=np.hypot(xx-D['px'][i],yy-D['py'][i]); c=(r>7)&(r<15)&~mal
    for _ in range(4): m,s=np.median(I[c]),1.4826*np.median(np.abs(I[c]-np.median(I[c]))); c&=np.abs(I-m)<3*s
    w=map_coordinates((~mal).astype(float),co,order=1,cval=0).reshape(K,K); v=map_coordinates(np.where(mal,m,I)-m,co,order=1,cval=0).reshape(K,K)
    ok=w>.95; C[i][ok]=v[ok]; E[i][ok]=s; L[i]=map_coordinates(D['onda'][i].astype(float),co,order=1,mode='nearest').reshape(K,K); A[i]=map_coordinates(D['ancho'][i].astype(float),co,order=1,mode='nearest').reshape(K,K)
def lin(l0,extra=0.,lado=4.,offs=None):
    """mapa de altura y de sigmas de una linea"""
    H=np.full((K,K),np.nan); S=H.copy()
    for j in range(K):
        for k in range(K):
            l,v,a,er=L[:,j,k],C[:,j,k],A[:,j,k],E[:,j,k]; an=np.hypot(np.median(a[np.abs(l-l0)<.1]),extra); q=np.isfinite(v)&(np.abs(l-l0)<lado*an)
            if q.sum()<8: continue
            d=l[q]-l0; G=np.exp(-4*np.log(2)*d**2/(a[q]**2+extra**2)); X=np.c_[G,np.ones(len(d)),d/an,(d/an)**2]; s=np.hypot(er[q],.02*np.abs(v[q]))
            if G.max()<.5: continue
            try: Q=np.linalg.inv((X/s[:,None]**2).T@X)
            except np.linalg.LinAlgError: continue
            p=Q@(X.T@(v[q]/s**2)); re=(v[q]-X@p)/s; H[j,k]=p[0]; S[j,k]=p[0]/np.sqrt(Q[0,0]*max(1,(re*re).sum()/max(1,len(d)-4)))
    return H,S

def isla(S, u):
    """casillas de la isla mas grande por encima de u, y la isla"""
    Q, n = label(np.nan_to_num(S, nan=-9) > u); t = np.bincount(Q.ravel()); t[0] = 0; return (int(t.max()), Q == t.argmax()) if n else (0, Q > 0)

def cruza(M):
    """fraccion de casillas, de la mas brillante para abajo, con que un camino cruza de la primera fila a la ultima"""
    v = np.sort(M.ravel())[::-1]; a, b = 1, len(v)
    while a < b:
        m = (a + b) // 2; Q, _ = label(M >= v[m - 1])
        if np.intersect1d(Q[0][Q[0] > 0], Q[-1][Q[-1] > 0]).size: b = m
        else: a = m + 1
    return a / len(v)

def golpe(h5, n=64, P=75):
    """Resume el espectrograma de CHIME en n escalones de frecuencia (400 a 800 MHz), en unidades de ruido."""
    import h5py
    f = h5py.File(h5)["frb"]; c = f["calibrated_wfall"][:][::-1]; off = np.r_[0:P - 20, P + 40:c.shape[1]]; ok = ~(np.isnan(c).any(1) | (c == 0).all(1)); c = np.where(ok[:, None], c, 0)
    s = c[:, off].std(1); ok &= s > 0; z = (c - c[:, off].mean(1, keepdims=True)) / np.where(ok, s, 1)[:, None]; B = []; e_ = np.linspace(0, len(c), n + 1).astype(int)
    for a, b in zip(e_, e_[1:]):
        k = np.arange(a, b)[ok[a:b]]; B.append(z[k].sum(0) / len(k) ** .5 if len(k) >= .12 * (b - a) else np.full(c.shape[1], np.nan))
    np.savez_compressed("golpe_FRB20190425A.npz", B=np.array(B, "f4"), mhz=400 + 400 * (np.arange(n) + .5) / n, pico=P, dt_ms=0.9830399649217725)

if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1: golpe(sys.argv[1])
    G = np.load("golpe_FRB20190425A.npz"); B, P = G["B"], int(G["pico"]); M = B[~np.isnan(B[:, 0])][:, P - 40:P + 41]; r = np.random.default_rng(0); R = {}
    N = [cruza(r.permutation(M.ravel()).reshape(M.shape)) for _ in range(300)]; T = [cruza(r.normal(size=(200, 200))) for _ in range(60)]
    R["golpe"] = dict(cruza=cruza(M), revuelto=float(np.mean(N)), revuelto_min=float(min(N)), regla_teorica=.592746, regla_medida=float(np.mean(T)))
    z = 1 + e.Z; blancos = [.85, 1.15, 1.45, 1.56, 2.45, 2.60, 2.75, 2.90, 3.90, 4.02, 4.30, 4.36, 4.50, 4.62, 4.72]
    V = [lin(l)[1] for l in blancos]; r_ = np.hypot(XE, YN); W = (L > 1.5) & (L < 1.8); R["mapas"] = {}; sal = {"continuo": np.nanmedian(np.where(W, C, np.nan), 0)}
    for nom, l0, x in (("carbono", 3.32 * z, .08), ("hidrogeno", 4.0523 * z, 0)):
        H, S = lin(l0, x); sal[nom], sal[nom + "_s"] = H, S; R["mapas"][nom] = {}
        for u in (1.5, 2.0): t, Q = isla(S, u); nul = [isla(v, u)[0] for v in V] + [isla(-v, u)[0] for v in V]; R["mapas"][nom][str(u)] = dict(isla=t, control_max=max(nul), controles=len(nul), llega_al_este=float(XE[Q].max()) if t else None, centro=[float(XE[Q].mean()), float(YN[Q].mean())] if t else None)
    cr = np.hypot(XE - 34.9, YN + 1) < 11; h = sal["carbono"]; vac = (r_ > 30) & (r_ < 65) & (np.nan_to_num(sal["continuo"], nan=9) < .05) & ~cr; R["carbono_en_el_circulo"] = [float(np.nanmean(h[cr])), float(1.4826 * np.nanmedian(np.abs(h[vac] - np.nanmedian(h[vac])))), float(np.nanmax(h))]
    dm = 128.15773569; pc = 3.0857e18; R["electrones"] = dict(dm=dm, por_cm2=dm * pc, via_lactea_por_cm2=[39 * pc, 49 * pc], miligramos_de_gas=dm * pc * 1.6726e-24 * 1e3, retraso_800_a_400_s=4.148808 * dm * (.4 ** -2 - .8 ** -2) / 1e3)
    np.savez_compressed("mapas_ugc10667.npz", este=g, norte=g, **sal); json.dump(R, open("percolacion.json", "w"), indent=1); print(json.dumps(R, indent=1))

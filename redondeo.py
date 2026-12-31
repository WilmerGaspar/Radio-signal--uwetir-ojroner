"""Cuanto cambia la tabla de los 266 si se cuenta el redondeo de CHIME (revision del 31 dic 2026).
CHIME alinea cada canal con ceil(), asi que los canales de una banda quedan corridos entre 0 y 1 punto. ley2_candidatos.py no lo cuenta; aqui se agrega como una caja de un punto.
Uso: python3 redondeo.py   (unos 2 minutos; escribe redondeo.json)"""
import os; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import csv, json, numpy as np, ley2_candidatos as L
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from scipy.special import erfcx
from comparar_catalogo import leer_catalogo
K = ("ok_minus4", "two_components_preferred", "ambiguous", "unexplained")

def pulso2(tf,h,t0,s,tau,ancho):
    """el mismo pulso, mas una caja de un punto: CHIME alinea cada canal con ceil(), asi que los canales de una banda quedan corridos entre 0 y 1 punto"""
    z=(s/tau-(tf-t0)/s)/2**.5; g=-.5*((tf-t0)/s)**2; v=np.where(z>0,np.exp(g)*erfcx(np.maximum(z,0)),0); n=z<=0
    v[n]=2*np.exp(np.clip(s*s/(2*tau*tau)-(tf[n]-t0)/tau,-700,50))-np.exp(g[n])*erfcx(-z[n])
    x=tf-h/2; X=np.r_[x,x[-1]+h]
    for a in (max(ancho,h),L.OS*h): c=np.r_[0,np.cumsum(v)]*h; v=(np.interp(tf+a/2,X,c)-np.interp(tf-a/2,X,c))/a
    return v.reshape(-1,L.OS).mean(1)

def uno(a): L.pulso = pulso2; return L.uno(a)

if __name__ == "__main__":
    C = leer_catalogo(); V = {r["name"]: r["class"] for r in csv.DictReader(open("ley2_tabla.csv"))}; o = []
    with ProcessPoolExecutor(4) as X: S = list(X.map(uno, [(n, float(C[n][0]["dm_fitb"])) for n in V], chunksize=3))
    for r in S:      # la misma regla de ley2_juntas.py
        c = max(1, r["libre"]["chi"] / r["libre"]["n"]); f, w, d = ((r[m]["chi"] - r["libre"]["chi"]) / c for m in ("fijo", "ancho", "doble")); o.append((r["nombre"], r["libre"]["x"][4], r["libre"]["err"] * c ** .5, K[0 if f <= 16 else 1 if d < -25 else 2 if min(d, w) <= 9 else 3]))
    a = [q[1] for q in o if q[2] <= 1]; R = dict(mediana=round(float(np.median(a)), 2), con_error_1_o_menos=len(a), clases=Counter(q[3] for q in o), sin_explicar=[(q[0], round(q[1], 2), round(q[2], 2)) for q in o if q[3] == K[3]], cambian=[(q[0], V[q[0]], q[3]) for q in o if q[3] != V[q[0]]]); json.dump(R, open("redondeo.json", "w"), indent=0); print(json.dumps(R))

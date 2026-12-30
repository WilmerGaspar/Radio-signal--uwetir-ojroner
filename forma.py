"""Que dice la senal de lo que dio el golpe (H11 y la medida del tamano, en HIPOTESIS.md). Escribe forma.json.
1. copia: en los 25 estallidos dobles, la proporcion entre los dos pulsos es la misma en todas las bandas?
2. salto: cuanto tarda en encenderse? Eso limita el tamano del motor a la distancia que recorre la luz."""
import glob, json, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import least_squares
from scipy.stats import chi2
from comparar_catalogo import leer_catalogo
from ley2_candidatos import preparar, ajustar, pulso, OS, K
sys.argv = sys.argv[:1]; from ley2_juntas import lee
C_KM = 299792.458

ARR = ((None, 1.), (1., 1.), (.3, .6), (3., .6), (None, 1.6)); MAS = tuple((a, k) for a in (.1, .5, 2., 10.) for k in (.5, 1., 2.)); ANCHOS = ((0., 0.), (-.7, .3), (.5, -.5))

def copia(d, x0, r0, arr=ARR, anchos=((0., 0.),)):
    """Dos pulsos con -4 y UNA proporcion para todas las bandas. Altura y fondo libres en cada banda."""
    Y, nu, dt = d["Y"], d["nu"], d["dt"]; n = Y.shape[1]; h = dt / OS; tf = (np.arange(n * OS) - (OS - 1) / 2) * h; r = nu / 600; dd = K * (1 / nu ** 2 - 1 / 600 ** 2)
    def piezas(q):
        for i in range(len(nu)):
            t0, s, tau = q[0] + dd[i] * q[3], np.clip(np.exp(q[1]), .03, 300), np.clip(np.exp(q[2]) * r[i] ** -4., .02, 2000)
            A = np.array([pulso(tf, h, t0, s, tau, d["borron"][i]) + np.exp(q[5]) * pulso(tf, h, t0 + np.exp(q[4]), s, tau, d["borron"][i]), np.ones(n)]).T; yield A @ np.linalg.lstsq(A, Y[i], rcond=None)[0]
    f = lambda q: np.concatenate([y - m for y, m in zip(Y, piezas(q))] + [[q[3] / .5]]); lo = [d["p"] - 40, np.log(.05), np.log(.05), -3, np.log(.5 * dt), np.log(.01)]; hi = [d["p"] + 15, np.log(40), np.log(400), 3, np.log(80.), np.log(100.)]; best = None
    for (a, k), (u, v) in ((a, b) for a in arr for b in anchos):
        q0 = np.clip([x0[0], x0[1] + u, x0[2] + v, x0[3], x0[4] + np.log(k), np.log(a or r0)], np.array(lo) + .01, np.array(hi) - .01); q = least_squares(f, q0, x_scale=[1, .3, .3, .05, .3, .5], bounds=(lo, hi), max_nfev=80)
        if best is None or q.cost < best.cost: best = q
    return dict(chi=float(2 * best.cost), x=[float(v) for v in best.x], curva=list(piezas(best.x)))

def alturas(d, x):
    """Altura de cada pulso por banda, en el ajuste doble ya hecho."""
    n = d["Y"].shape[1]; h = d["dt"] / OS; tf = (np.arange(n * OS) - (OS - 1) / 2) * h; o = []
    for i, nu in enumerate(d["nu"]):
        t0 = x[0] + K * (1 / nu ** 2 - 1 / 600 ** 2) * x[3]; tau = np.clip(np.exp(x[2]) * (nu / 600) ** -4., .02, 2000); s = np.clip(np.exp(x[1]), .03, 300); A = np.array([pulso(tf, h, t0, s, tau, d["borron"][i]), pulso(tf, h, t0 + np.exp(x[4]), s, tau, d["borron"][i]), np.ones(n)]).T
        c = np.linalg.lstsq(A, d["Y"][i], rcond=None)[0]; e = np.sqrt(np.diag(np.linalg.pinv(A.T @ A))); o.append([float(v) for v in (c[0], e[0], c[1], e[1])])
    return o

def prueba(d):
    q = ajustar(d, "doble"); a = np.array(alturas(d, q["x"])); r0 = float(np.clip(np.maximum(a[:, 2], 0).sum() / max(a[:, 0].sum(), 1e-9), .02, 50)); c = copia(d, q["x"], r0); n = q["n"] - len(d["nu"]) - 1; g = max(1, q["chi"] / n); m = len(d["nu"]) - 1
    if chi2.sf(max(0, (c["chi"] - q["chi"]) / g), m) < .001:      # un ajuste atorado tambien da rechazo: 36 arranques mas antes de creerlo
        e = copia(d, q["x"], r0, MAS, ANCHOS); c = e if e["chi"] < c["chi"] else c
    return q, a, c, (c["chi"] - q["chi"]) / g

def uno(t):
    n, dm = t; d = preparar(n, dm); q, a, c, dx = prueba(d); g = len(d["nu"]) - 1; z = np.load(f"bandas_cat2/{n}.npz"); rng = np.random.default_rng(int(dm * 10) + 11); F = []
    for _ in range(3):
        Y = []
        for m, k in zip(c["curva"], d["k"]): y = z["B"][k][z["off"]].astype(float); y = (y - y.mean()) / y.std(); Y.append(np.array(m) + np.resize(np.roll(y, rng.integers(len(y))), len(m)))
        F.append(float(prueba(dict(d, Y=np.array(Y)))[3]))
    return dict(nombre=n, bandas=g + 1, dchi=float(dx), p=float(chi2.sf(max(dx, 0), g)), separacion_ms=float(np.exp(q["x"][4])), proporcion=float(np.exp(c["x"][5])), nu=[float(v) for v in d["nu"]], alturas=a.tolist(), fabricadas=[float(chi2.sf(max(f, 0), g)) for f in F])

def salto(f):
    z = np.load(f); B = z["B"].astype(float); y = np.nansum(np.where(np.isfinite(B), B, 0), 0); off = z["off"]; y = y - y[off].mean(); s = y[off].std(); p = int(y.argmax()); k = max(range(max(1, p - 4), p + 1), key=lambda k: y[k] - y[k - 1]); j = y[k] - y[k - 1]; nb = 0
    for b in B:      # el mismo salto, visto por separado en cada banda: una interferencia sale en una sola
        if np.isfinite(b).all() and (e := b[off].std()) > 0: b = b - b[off].mean(); w = b[max(0, p - 15):p + 60].max(); nb += bool(w > 0 and (b[k] - b[k - 1] - 3 * e * 2 ** .5) / w >= .5)
    return dict(nombre=f.split("/")[-1][:-4], dt=float(z["dt"]), salto=float(j / y[p]), minimo=float((j - 3 * s * 2 ** .5) / y[p]), sn=float(y[p] / s), k=k, bandas=int(nb))

if __name__ == "__main__":
    C = leer_catalogo(); L = [r["nombre"] for s in ("", "_b") for r in lee(s)[0] if r["clase"] == 1]
    with ProcessPoolExecutor(4) as X: R = list(X.map(uno, [(n, float(C[n][0]["dm_fitb"])) for n in L]))
    S = sorted((salto(f) for f in glob.glob("bandas_cat2/FRB*.npz")), key=lambda r: -r["minimo"]); json.dump(dict(copias=R, saltos=S), open("forma.json", "w"), indent=1)
    print("no es copia sencilla:", sum(r["p"] < .001 for r in R), "de", len(R), "| copias fabricadas rechazadas:", sum(p < .001 for r in R for p in r["fabricadas"]), "de", 3 * len(R)); [print(r["nombre"], r["bandas"], "dchi %.1f p %.2g sep %.1f ms prop %.2f" % (r["dchi"], r["p"], r["separacion_ms"], r["proporcion"]), ["%.2f" % p for p in r["fabricadas"]]) for r in R]
    ok = [r for r in S if r["minimo"] >= .5 and r["bandas"] >= 2]; print("sin pedir dos bandas:", sum(r["minimo"] >= .5 for r in S), "| saltos que cuentan:", len(ok), "de", len(S)); [print(r["nombre"], "salto %.2f, minimo %.2f, S/N %.0f, bandas %d, 2 puntos = %.0f km" % (r["salto"], r["minimo"], r["sn"], r["bandas"], 2 * r["dt"] * 1e-3 * C_KM)) for r in ok[:8]]

"""Salieron todas las notas al mismo tiempo? Hora de llegada de cada banda, por separado, en los dos estallidos que no siguen el -4.
OJO: pensado DESPUES de ver los datos; es exploracion. A los datos ya se les quito el retraso del plasma (nu^-2) con la DM del catalogo.
1. t_i libre en cada banda (con eco segun ley de potencia, o libre en cada banda). Lo que quede como nu^-2 es un retoque de la DM; el resto es desfase de verdad.
2. Con ese resto: exponente de la dispersion y longitud (luz) que cabe en el desfase.  3. Segundo pulso de FRB20200401B: separacion en notas graves y agudas, y proporcion.
4. Controles: 40 golpes fabricados por estallido, con todas las notas a la vez, y 20 estallidos normales (la pieza patron y los 19 mejor medidos que cuadran con -4).
Uso: python3 tiempo.py   (escribe tiempo.json)"""
import csv, json, numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import least_squares, nnls
from scipy.stats import chi2 as CHI2
from ley2_candidatos import preparar, pulso, OS, K
from comparar_catalogo import leer_catalogo
C_KM_MS = 299.792458

def ajuste(d, n, eco, banda_t=True, sep_por_mitad=False):
    nu, Y = d["nu"], d["Y"]; N, m = Y.shape; h = d["dt"] / OS; tf = (np.arange(m * OS) - (OS - 1) / 2) * h; ne = 2 if eco == "ley" else N; ns = 0 if n == 1 else (2 if sep_por_mitad else 1); alto = nu > 600
    lt = lambda q: q[N + 1] + q[N + 2] * np.log(nu / 600) if eco == "ley" else q[N + 1:N + 1 + N]
    def mod(q, todo=False):
        M, H, l = [], [], lt(q)
        for i in range(N):
            t = [q[i]] + ([q[i] + np.exp(q[N + 1 + ne + (int(alto[i]) if sep_por_mitad else 0)])] if n == 2 else []); A = np.array([pulso(tf, h, x, np.exp(q[N]), np.exp(l[i]), d["borron"][i]) for x in t] + [np.ones(m), -np.ones(m)]).T; c = nnls(A, Y[i])[0]; M.append(A @ c); H.append(c[:n])
        return (np.array(M), np.array(H)) if todo else np.array(M)
    best = None
    for a0 in (-1.8, -3.):
        e0 = [np.log(d["tau"]), a0] if eco == "ley" else list(np.log(d["tau"]) + a0 * np.log(nu / 600)); x0 = np.r_[np.full(N, d["p"]), np.log(d["dt"] * .5), e0, [np.log(7.4)] * ns]
        lo = np.r_[np.full(N, d["p"] - 8), np.log(.05), ([np.log(.05), -12] if eco == "ley" else np.full(N, np.log(.05))), [np.log(3.)] * ns]; hi = np.r_[np.full(N, d["p"] + 8), np.log(10), ([np.log(100), 8] if eco == "ley" else np.full(N, np.log(100))), [np.log(15.)] * ns]
        q = least_squares(lambda q: (Y - mod(q)).ravel(), x0, x_scale=np.r_[np.full(N, .3), .3, np.full(ne, .3), np.full(ns, .1)], bounds=(lo, hi), max_nfev=100)
        if best is None or q.cost < best.cost: best = q
    gl = Y.size - len(best.x) - N * (n + 1); g = max(1, 2 * best.cost / gl); cov = np.linalg.pinv(best.jac.T @ best.jac) * g; return best.x, cov, 2 * best.cost, gl, mod(best.x, True)[1], ne

def analiza(a, d=None):
    nom, dm, n, eco = a; d = d or preparar(nom, dm); nu = d["nu"]; N = len(nu); x, cov, chi, gl, H, ne = ajuste(d, n, eco); t, S = x[:N], cov[:N, :N]; W = np.linalg.pinv(S)
    A = np.array([np.ones(N), K * (1 / nu ** 2 - 1 / 600 ** 2)]).T; P = np.linalg.pinv(A.T @ W @ A); b = P @ A.T @ W @ t; r = t - A @ b; c2 = float(r @ W @ r); e = np.sqrt(np.diag(S))
    dmt = dm + b[1]; T = lambda be: 1e0 * K * dmt / 600 ** 2 * ((nu / 600) ** be - 1)                                   # exponente de la dispersion, dejando libre hora y DM
    B = np.array([np.ones(N), K * (1 / nu ** 2 - 1 / 600 ** 2), K * dmt / 600 ** 2 * (nu / 600) ** -2 * np.log(nu / 600)]).T; Q = np.linalg.pinv(B.T @ W @ B); v = Q @ B.T @ W @ t
    return dict(nombre=nom, pulsos=n, eco=eco, chi2=round(chi, 1), gl=gl, nu=nu.round(1).tolist(), hora_ms=(t - b[0]).round(3).tolist(), err_ms=e.round(3).tolist(), resto_ms=r.round(3).tolist(), dDM=round(float(b[1]), 4), dDM_err=round(float(P[1, 1] ** .5), 4), chi2_resto=round(c2, 1), gl_resto=N - 2, p=round(float(CHI2.sf(c2, N - 2)), 3), rms_ms=round(float(np.sqrt(np.average(r ** 2, weights=1 / e ** 2))), 3), rango_ms=round(float(np.ptp(r)), 3), exponente=round(float(-2 + v[2]), 6), exponente_err=round(float(Q[2, 2] ** .5), 6), retraso_total_s=round(float(K * dm / 400.195 ** 2 / 1e3), 3))

def fabricado(a):
    """Golpe con el eco medido y TODAS las notas a la vez, sobre ruido real de cada banda."""
    nom, dm, n, k = a; d = preparar(nom, dm); nu, N, m = d["nu"], len(d["nu"]), d["Y"].shape[1]; x, cov, chi, gl, H, ne = ajuste(d, n, "ley"); h = d["dt"] / OS; tf = (np.arange(m * OS) - (OS - 1) / 2) * h; rng = np.random.default_rng(k); z = np.load(f"bandas_cat2/{nom}.npz"); t0 = np.average(x[:N], weights=1 / np.diag(cov)[:N]); Y = []
    for i in range(N):
        tau = np.exp(x[N + 1] + x[N + 2] * np.log(nu[i] / 600)); y = z["B"][d["k"][i]][z["off"]].astype(float); y = (y - y.mean()) / y.std()
        Y.append(sum(H[i][j] * pulso(tf, h, t, np.exp(x[N]), tau, d["borron"][i]) for j, t in enumerate([t0] + ([t0 + np.exp(x[-1])] if n == 2 else []))) + np.resize(np.roll(y, rng.integers(len(y))), m) * max(1, chi / gl) ** .5)
    r = analiza((nom, dm, n, "ley"), dict(d, Y=np.array(Y))); return nom, r["chi2_resto"], r["dDM"] / r["dDM_err"], r["rms_ms"]

def copia(nom, dm):
    """Es el segundo pulso una copia del primero? La misma proporcion en todas las bandas, contra una proporcion libre en cada una."""
    d = preparar(nom, dm); nu, Y = d["nu"], d["Y"]; N, m = Y.shape; x, cov, chi, gl, H, ne = ajuste(d, 2, "ley"); h = d["dt"] / OS; tf = (np.arange(m * OS) - (OS - 1) / 2) * h
    def f(q):
        o = []
        for i in range(N): a, b = (pulso(tf, h, t, np.exp(q[N]), np.exp(q[N + 1] + q[N + 2] * np.log(nu[i] / 600)), d["borron"][i]) for t in (q[i], q[i] + np.exp(q[N + 3]))); A = np.array([a + np.exp(q[N + 4]) * b, np.ones(m)]).T; o.append(Y[i] - A @ np.linalg.lstsq(A, Y[i], rcond=None)[0])
        return np.ravel(o)
    q = least_squares(f, np.r_[x, np.log(.1)], x_scale=np.r_[np.full(N, .3), .3, .3, .3, .1, .3], max_nfev=80); D = float((2 * q.cost - chi) / max(1, chi / gl)); return dict(proporcion=round(float(np.exp(q.x[-1])), 3), empeora_chi2=round(D, 1), gl=N - 1, p=round(float(CHI2.sf(D, N - 1)), 3))

if __name__ == "__main__":
    C = leer_catalogo(); dm = lambda n: float(C[n][0]["dm_fitb"]); T = [("FRB20210922E", dm("FRB20210922E"), 1, "ley"), ("FRB20210922E", dm("FRB20210922E"), 1, "suelto"), ("FRB20200401B", dm("FRB20200401B"), 2, "ley"), ("FRB20200401B", dm("FRB20200401B"), 2, "suelto")]
    G = sorted((r for r in csv.DictReader(open("ley2_tabla.csv")) if r["class"] == "ok_minus4" and r["n_bands"] == "8" and float(r["dchi2_two_components"]) > -20), key=lambda r: float(r["err_m3"]))[:19]
    with ProcessPoolExecutor(4) as X: R = list(X.map(analiza, T)); NOR = list(X.map(analiza, [("patron_FRB20210415C", dm("FRB20210415C"), 1, "ley")] + [(r["name"], dm(r["name"]), 1, "ley") for r in G])); F = list(X.map(fabricado, [(n, dm(n), k, s) for n, k in (("FRB20210922E", 1), ("FRB20200401B", 2)) for s in range(40)], chunksize=5))
    FAB = {n: dict(chi2_resto_mediana=round(float(np.median([f[1] for f in F if f[0] == n])), 1), iguales_o_peores_que_el_real=sum(f[1] >= next(r["chi2_resto"] for r in R if r["nombre"] == n and r["eco"] == "ley") for f in F if f[0] == n), de=40, rms_ms_mediana=round(float(np.median([f[3] for f in F if f[0] == n])), 3)) for n in ("FRB20210922E", "FRB20200401B")}
    zs = [r["dDM"] / r["dDM_err"] for r in NOR]; NORM = dict(cuantos=len(NOR), dDM_dispersion_en_sigmas=round(float(np.std(zs)), 2), dDM_abs_mediana=round(float(np.median([abs(r["dDM"]) for r in NOR])), 3), dDM_abs_max=max(abs(r["dDM"]) for r in NOR), con_resto_igual_o_peor_que_FRB20210922E=[r["nombre"].replace("patron_", "") for r in NOR if r["chi2_resto"] >= next(q["chi2_resto"] for q in R if q["nombre"] == "FRB20210922E" and q["eco"] == "ley")], rms_ms=[min(r["rms_ms"] for r in NOR), max(r["rms_ms"] for r in NOR)])
    d = preparar("FRB20200401B", dm("FRB20200401B")); N = len(d["nu"]); x, cov, chi, gl, H, ne = ajuste(d, 2, "ley", sep_por_mitad=True); x1, cov1, chi1, gl1, H1, _ = ajuste(d, 2, "ley"); s = np.exp(x[-2:]); es = s * np.sqrt(np.diag(cov)[-2:]); s1 = float(np.exp(x1[-1])); e1 = float(s1 * cov1[-1, -1] ** .5)
    S2 = dict(separacion_ms=round(s1, 3), err=round(e1, 3), graves_ms=round(float(s[0]), 2), graves_err=round(float(es[0]), 2), agudas_ms=round(float(s[1]), 2), agudas_err=round(float(es[1]), 2), proporcion_por_banda=(H1[:, 1] / H1[:, 0]).round(3).tolist(), luz_km=round(s1 * C_KM_MS), copia=copia("FRB20200401B", dm("FRB20200401B")))
    for r in R: print(json.dumps(r))
    print(json.dumps(S2)); print(json.dumps(FAB)); print(json.dumps(NORM)); json.dump(dict(bandas=R, segundo_pulso=S2, fabricados=FAB, normales=NORM), open("tiempo.json", "w"), indent=0)

"""Pone a prueba HIPOTESIS.md con los estallidos nuevos (curvas_bandas/) y mide la ley del brillo."""
import json, glob, os, numpy as np
from multiprocessing import Pool
from scipy.stats import binomtest, spearmanr
from leyes import *
from bajar_bandas import lista, N_CONF
num = lambda r, k: float(r[k]) if r[k] not in ("", "nan") else float("nan")

def uno(a):
    f, tau, terr = a; z = np.load(f); x = z["x"]; dt = float(z["dt_ms"]); pk = pico(x); F = fuerza(x, "intensidad"); n = len(x); rng = np.random.default_rng(n + pk)
    off = np.r_[x[:max(0, pk - 20)], x[pk + 40:]]
    d = dict(nombre=os.path.basename(f)[:-4], fuerza=F, dt_ms=dt, tau_oficial=tau, flecha=flecha(x, pk), invertida=flecha(x[::-1], n - 1 - pk), calce=[round(float(v), 4) for v in z["calce"]])
    q = rng.choice(off, n); d["ruido"] = flecha(q, pico(q))
    ancho = max(1., tau / dt if tau == tau else 1.); t = np.arange(n); g = np.exp(-.5 * ((t - n // 2 - rng.uniform(-.5, .5)) / ancho) ** 2); g = g / g.max() * x[max(0, pk - 1):pk + 2].max() + rng.choice(off, n); d["simetrico"] = flecha(g, pico(g))
    if F >= 15 and tau >= 2 and terr > 0: d["eco"] = ajustar_eco(z["bandas"].astype(float), dt, tau)
    return d

def brillo(S):
    B = [R[0] for R in S.values()]; ok = [r for r in B if r["repeater_name"].strip() in ("", "nan") and r["excluded_flag"] not in ("1", "True") and r["sidelobe_flag"] not in ("1", "True")]
    F = np.array([num(r, "fluence") for r in ok]); F = F[F > 0]; out = {}
    for m in (5, 7, 10, 15, 20, 30): q = F[F >= m]; a = len(q) / np.log(q / m).sum(); out[m] = dict(n=len(q), exponente=-float(a), err=float(a / np.sqrt(len(q))))
    return out, np.sort(F)

def revuelta(a):            # control agregado despues: las mismas bandas con las frecuencias revueltas
    n, tau, k = a; z = np.load(f"curvas_bandas/{n}.npz"); B = z["bandas"].astype(float); ok = [i for i in range(8) if np.isfinite(B[i]).all() and fuerza(B[i], "intensidad") >= 8]
    C = np.full_like(B, np.nan); C[ok] = B[np.random.default_rng(k).permutation(ok)]; e = ajustar_eco(C, float(z["dt_ms"]), tau); return e["alfa"] if e else float("nan")

if __name__ == "__main__":
    S = leer_catalogo(); fs = [f for f in (f"curvas_bandas/{q[1].split('_')[0]}.npz" for q in lista()[:N_CONF]) if os.path.exists(f)]; A = [(f, num(S[os.path.basename(f)[:-4]][0], "scat_time") * 1e3, num(S[os.path.basename(f)[:-4]][0], "scat_time_err")) for f in fs]
    with Pool(4) as p: T = p.map(uno, A, chunksize=2)
    R = [d for d in T if d["fuerza"] >= 15]; n = len(R); v = lambda k: np.array([d[k] for d in R]); out = dict(bajados=len(T), usados=n)
    for k in ("flecha", "invertida", "ruido", "simetrico"): c = int((v(k) > 0).sum()); b = binomtest(c, n, .5, alternative="greater"); ci = binomtest(c, n).proportion_ci(method="wilson"); out[k] = dict(positivos=c, n=n, p=b.pvalue, ic95=[ci.low, ci.high], mediana=float(np.median(v(k)))); print(k, out[k])
    con = np.array([d["tau_oficial"] > 0 for d in R]); r = spearmanr(v("flecha"), v("tau_oficial"), alternative="greater"); out["H2"] = dict(rho=float(r[0]), p=float(r[1])); print("H2", out["H2"])
    for nm, m in (("con eco oficial", con), ("sin eco oficial", ~con)): out[nm] = [int((v("flecha")[m] > 0).sum()), int(m.sum())]; print(nm, out[nm])
    E = [d for d in R if d.get("eco")]; al = np.array([d["eco"]["alfa"] for d in E]); er = np.array([d["eco"]["err"] for d in E]); print("H3 ajustes", len(E), "de", sum("eco" in d for d in R))
    q = np.random.default_rng(0); 
    for nm, m in (("todos", er > 0), ("bien medidos (error < 1)", er < 1)):
        a = al[m]; bs = np.median(a[q.integers(0, len(a), (4000, len(a)))], 1); out["H3 " + nm] = dict(n=len(a), mediana=float(np.median(a)), ic95=[float(t) for t in np.quantile(bs, [.025, .975])]); print("H3", nm, out["H3 " + nm], "cuartiles", np.percentile(a, [25, 75]).round(2))
    with Pool(4) as p: Q = p.map(revuelta, [(d["nombre"], d["tau_oficial"], 100 * j + i) for j in range(6) for i, d in enumerate(E)], chunksize=1)
    out["H3 frecuencias revueltas"] = float(np.nanmedian(Q)); print("H3 con frecuencias revueltas", out["H3 frecuencias revueltas"])
    # comparacion con Pushchino: FRB 20190203, 211 ms a 110.25 MHz (arXiv:2410.13561). El eco del catalogo esta dado a 400.2 MHz.
    U = [R[0] for R in S.values() if R[0]["catalog1_flag"] == "1" and len(R) == 1]; t6 = np.array([num(r, "scat_time") for r in U if num(r, "scat_time") > 0 and num(r, "scat_time_err") > 0]) * 1e3 * (400.2 / 600) ** 4; p6 = 211 * (110.25 / 600) ** 4
    out["pushchino"] = dict(n=len(t6), mediana600=float(np.median(t6)), mediana110_s=float(np.median(t6) * (600 / 110.25) ** 4 / 1e3), frb20190203_600=p6, fraccion_mas_eco=float((t6 > p6).mean())); print(out["pushchino"])
    out["brillo"], _ = brillo(S); print({k: (round(b["exponente"], 2), round(b["err"], 2)) for k, b in out["brillo"].items()})
    json.dump(dict(resumen=out, estallidos=T), open("confirmacion.json", "w"), indent=1)

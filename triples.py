"""H12 (HIPOTESIS.md): pueden tres golpes normales pegados hacerse pasar por un eco raro?
Uso: python3 triples.py azar | duelo | resumen     (azar y duelo tardan varios minutos; resumen escribe triples.json)"""
import os; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
from dos_raros import RAROS, ajuste, leer
from ley2_candidatos import ajustar, pulso, OS, K
from comparar_catalogo import leer_catalogo
PARES = [(1., 2.), (1., 5.), (2., 5.), (2., 7.4), (3.5, 7.4), (2., 11.), (5., 11.), (7.4, 11.), (3.5, 18.)]; UNO = [(s,) for s in (.6, 1., 2., 5., 7.4, 14.)]
N_R = dict(zip(RAROS, (1, 2)))
DOBLES = [(r["separacion_ms"], np.log(r["nu"]), np.array([[a[0], a[2]] for a in r["alturas"]]).clip(0)) for r in json.load(open("forma.json"))["copias"]]

def ruido(n, d, rng):
    z = np.load(f"bandas_cat2/{n}.npz"); o = []
    for k in d["k"]: y = z["B"][k][z["off"]].astype(float); y = (y - y.mean()) / y.std(); o.append(np.resize(np.roll(y, rng.integers(len(y))), d["Y"].shape[1]))
    return np.array(o)

def receta(cual, nu, rng):
    """Separaciones de los golpes 2 y 3 (desde el primero) y peso de cada golpe en cada banda; los pesos suman 1."""
    if cual == "medida":
        (s2, l2, a2), (s3, l3, a3) = (DOBLES[i] for i in rng.integers(len(DOBLES), size=2)); v = [np.interp(np.log(nu), l, (a[:, 1] / a[:, 0].clip(1e-9)).clip(0, 50)) for l, a in ((l2, a2), (l3, a3))]; s = [s2, s3]
    else: s = np.exp(rng.uniform(0, np.log(18), 2)); v = [np.exp(rng.uniform(np.log(.1), 0)) * (nu / 600) ** rng.uniform(-3, 3) for _ in range(2)]
    w = np.array([np.ones(len(nu)), *v]).T; return [float(q) for q in s], w / w.sum(1, keepdims=True)

def mide(d):
    r = {m: ajustar(d, m) for m in ("libre", "fijo", "ancho", "doble")}; c = max(1, r["libre"]["chi"] / r["libre"]["n"]); f, a, b = ((r[m]["chi"] - r["libre"]["chi"]) / c for m in ("fijo", "ancho", "doble"))
    return dict(alfa=r["libre"]["x"][4], err=r["libre"]["err"] * c ** .5, fijo=f, ancho=a, doble=b, clase=0 if f <= 16 else 1 if b < -25 else 2 if min(a, b) <= 9 else 3)      # la misma regla de ley2_juntas.py

def azar(a):
    n, dm, cual, base, g, semilla = a      # OJO: "medida" y "amplia" tienen 6 letras, asi que comparten semilla (ver HIPOTESIS.md); no se cambia para que triples_azar.json se pueda repetir
    rng = np.random.default_rng([semilla, len(cual), int(dm)]); d = leer(n, dm); nu = d["nu"]; m = d["Y"].shape[1]; o = dict(nombre=n, receta=cual, semilla=semilla)
    if cual == "control": Y = np.array(base["curva"])
    else:
        s, w = receta(cual, nu, rng); x = base["x"]; h = d["dt"] / OS; tf = (np.arange(m * OS) - (OS - 1) / 2) * h; T = np.array(base["alturas"]).sum(1); o |= dict(separaciones=s, pesos=w.round(3).tolist())
        Y = np.array([sum(T[i] * w[i, j] * pulso(tf, h, x[0] + K * (1 / nu[i] ** 2 - 1 / 600 ** 2) * x[2] + t, np.exp(x[1]), np.exp(x[3]) * (nu[i] / 600) ** -4., d["borron"][i]) for j, t in enumerate([0., *s])) for i in range(len(nu))])
    Y = Y + ruido(n, d, rng) * g; return o | mide(dict(d, Y=Y, p=float(Y.sum(0).argmax() * d["dt"])))

def vara(d, nR, extra): R = ajuste(d, nR, "libre", UNO if nR == 2 else [()]); T = ajuste(d, 3, "fijo", PARES + extra); return dict(D=(R["chi2"] - T["chi2"]) / max(1, R["chi2"] / R["gl"]), alfa=R["alfa"], chi2_R=R["chi2"], chi2_T=T["chi2"])

def duelo(a):
    n, dm, nR, mundo, curva, g, extra, semilla = a; d = leer(n, dm)
    if mundo != "real": d = dict(d, Y=np.array(curva) + ruido(n, d, np.random.default_rng([semilla, nR, ord(mundo), int(dm)])) * g)
    return dict(nombre=n, pulsos_R=nR, mundo=mundo, semilla=semilla) | vara(d, nR, extra)

def bases(t):
    n, dm = t; d = leer(n, dm); T = min((ajuste(d, 3, "fijo", [p]) for p in PARES + [(1.84, 5.), (2.46, 7.31)]), key=lambda r: r["chi2"]); return n, dict(T=T, R1=ajuste(d, 1, "libre", [()]), R2=ajuste(d, 2, "libre", UNO))

if __name__ == "__main__":
    C = leer_catalogo(); dm = {n: float(C[n][0]["dm_fitb"]) for n in RAROS}; que = sys.argv[1]; corto = "--corto" in sys.argv; g = lambda r: max(1, r["chi2"] / r["gl"]) ** .5
    if que in ("azar", "duelo"):
        with ProcessPoolExecutor(4) as X:
            B = dict(X.map(bases, dm.items())); print({n: {k: r["chi2"] for k, r in b.items()} for n, b in B.items()}, flush=True)
            if que == "azar": L = [(n, dm[n], c, B[n]["T" if c != "control" else f"R{N_R[n]}"], g(B[n]["T"]), 90000 + s if corto else s) for n in RAROS for c, k in (("medida", 200), ("amplia", 200), ("control", 100)) for s in range(1 if corto else k)]
            else: L = [(n, dm[n], q, m, None if m == "real" else B[n]["T" if m == "T" else f"R{q}"]["curva"], 1. if m == "real" else g(B[n]["T" if m == "T" else f"R{q}"]), [tuple(B[n]["T"]["separacion_ms"])], 90000 + s if corto else s) for n, q in ((RAROS[0], 1), (RAROS[1], 2), (RAROS[0], 2)) for m in ("real", "T", "R") for s in range(1 if corto or m == "real" else 120)]
            R = list(X.map({"azar": azar, "duelo": duelo}[que], L, chunksize=1 if corto else 5))
        if corto: print(len(R), "piezas de ensayo corrieron (sin mirar el resultado)")
        else: json.dump(dict(bases={n: {k: {q: v for q, v in r.items() if q != "curva"} for k, r in b.items()} for n, b in B.items()}, piezas=R), open(f"triples_{que}.json", "w"), separators=(",", ":"))
    else:
        A, U = (json.load(open(f"triples_{q}.json")) for q in ("azar", "duelo")); raro = lambda r: r["clase"] == 3 and r["alfa"] > -2.5 and r["err"] <= .3; o = dict(azar={}, duelo={})
        for n in RAROS:
            for c in ("medida", "amplia", "control"): q = [r for r in A["piezas"] if r["nombre"] == n and r["receta"] == c]; o["azar"][f"{n} {c}"] = dict(piezas=len(q), tan_raros=sum(map(raro, q)), clases=[sum(r["clase"] == k for r in q) for k in range(4)], alfa_mediana=round(float(np.median([r["alfa"] for r in q])), 2), alfa_90=[round(float(v), 2) for v in np.percentile([r["alfa"] for r in q], (5, 95))])
        for n, q in ((RAROS[0], 1), (RAROS[1], 2), (RAROS[0], 2)):
            v = {m: np.array([r["D"] for r in U["piezas"] if (r["nombre"], r["pulsos_R"], r["mundo"]) == (n, q, m)]) for m in ("real", "T", "R")}; D = v["real"][0]; pT, pR = ((1 + int(k)) / (1 + len(v[m])) for k, m in (((v["T"] <= D).sum(), "T"), ((v["R"] >= D).sum(), "R")))
            o["duelo"][f"{n}, eco raro con {q}"] = dict(D_real=round(float(D), 1), D_si_fueran_tres_normales=[round(float(k), 1) for k in np.percentile(v["T"], (5, 50, 95))], D_si_fuera_eco_raro=[round(float(k), 1) for k in np.percentile(v["R"], (5, 50, 95))], pT=round(pT, 4), pR=round(pR, 4), veredicto="tres pulsos con -4, rechazados" if pT < .01 <= pR else "eco raro, rechazado" if pR < .01 <= pT else "no se puede decidir" if min(pT, pR) >= .01 else "ninguna describe bien los datos")
        json.dump(o, open("triples.json", "w"), indent=0, ensure_ascii=False); [print(k, a, b) for k, w in o.items() for a, b in w.items()]

"""Prueba dura de los que no cuadran con -4. OJO: escrita DESPUES de ver ley2_medidas.json; es exploracion, no confirmacion.
Agrega lo que los dos metodos no tenian: el ensanchamiento dentro de cada canal de CHIME (0.0244 MHz, crece como nu^-3).
Compara cuatro explicaciones con el mismo ruido, fondo libre por banda y una correccion de dispersion comun:
  libre    un pulso, exponente libre            fijo    un pulso, exponente -4
  ancho    un pulso, -4, y el ancho propio cambia con la frecuencia      doble    dos pulsos pegados, -4, alturas libres en cada banda"""
import json, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import least_squares
from scipy.special import erfcx
from comparar_catalogo import leer_catalogo
SUF = "_b" if "--b" in sys.argv else ""
OS = 6; K = 4.148808e6

def preparar(n, dm, B=None):
    z = np.load(f"bandas_cat2/{n}.npz"); B = z["B"].astype(float) if B is None else B; dt, off, nu, e4 = float(z["dt"]), z["off"], z["nu"], float(z["eco400"]); p = int(z["p"]); L = int(np.clip(5 * e4 / dt, 40, 400)); w = slice(max(0, p - 15), min(B.shape[1], p + L)); Y, k = [], []
    for i in range(8):
        y = B[i]
        if np.isfinite(y).all() and (s := y[off].std()) > 0 and max(np.convolve(y[w] / s, np.ones(m) / m ** .5, "valid").max() for m in (1, 3, 8, 20) if m < w.stop - w.start) >= 7: Y.append(y[w] / s); k.append(i)
    return dict(Y=np.array(Y), nu=nu[k], dt=dt, p=(p - w.start) * dt, borron=2 * K * dm * .0244140625 / nu[k] ** 3, tau=max(.3, e4 * (400.2 / 600) ** 4), k=k)

def pulso(tf, h, t0, s, tau, ancho):
    z = (s / tau - (tf - t0) / s) / 2 ** .5; g = -.5 * ((tf - t0) / s) ** 2; v = np.where(z > 0, np.exp(g) * erfcx(np.maximum(z, 0)), 0); n = z <= 0
    v[n] = 2 * np.exp(np.clip(s * s / (2 * tau * tau) - (tf[n] - t0) / tau, -700, 50)) - np.exp(g[n]) * erfcx(-z[n])
    c = np.r_[0, np.cumsum(v)] * h; x = tf - h / 2; f = lambda q: np.interp(q, np.r_[x, x[-1] + h], c); a = max(ancho, h); return ((f(tf + a / 2) - f(tf - a / 2)) / a).reshape(-1, OS).mean(1)

def ajustar(d, modo):
    Y, nu, dt = d["Y"], d["nu"], d["dt"]; n = Y.shape[1]; h = dt / OS; tf = (np.arange(n * OS) - (OS - 1) / 2) * h; r = nu / 600; dd = K * (1 / nu ** 2 - 1 / 600 ** 2)
    def piezas(q):
        al = q[4] if modo == "libre" else -4.; be = q[4] if modo == "ancho" else 0.
        for i in range(len(nu)):
            t0, s, tau = q[0] + dd[i] * q[3], np.clip(np.exp(q[1]) * r[i] ** be, .03, 300), np.clip(np.exp(q[2]) * r[i] ** al, .02, 2000); A = [pulso(tf, h, t0, s, tau, d["borron"][i]), np.ones(n)]
            if modo == "doble": A.append(pulso(tf, h, t0 + np.exp(q[4]), s, tau, d["borron"][i]))
            A = np.array(A).T; c = np.linalg.lstsq(A, Y[i], rcond=None)[0]
            if modo == "doble" and min(c[0], c[2]) < 0:
                T = [np.linalg.lstsq(A[:, u], Y[i], rcond=None)[0] for u in ([0, 1], [2, 1])]; j = int(np.argmin([((Y[i] - A[:, u] @ v) ** 2).sum() for u, v in zip(([0, 1], [2, 1]), T)])); yield A[:, [[0, 1], [2, 1]][j]] @ T[j]
            else: yield A @ c
    f = lambda q: np.concatenate([(y - m) for y, m in zip(Y, piezas(q))] + [[q[3] / .5]]); best = None; ini = {"libre": (-4., -1.5), "fijo": (None,), "ancho": (0., -2.), "doble": tuple(np.log(np.array([1.5, 4., 10.]) * max(dt, .4 * d["tau"] ** .5)))}[modo]
    lim = {"libre": (-12, 8), "fijo": (-1, 1), "ancho": (-8, 6), "doble": (np.log(.5 * dt), np.log(80.))}[modo]
    # Arranques: los primeros son los de la version original. Los de "otros" se agregaron el 1 ene 2027: sin ellos el ajuste de dos pulsos se quedaba corto en 31 de los 266 (ver HIPOTESIS.md)
    otros = {"libre": (-6., -2.5, 0.), "fijo": (None,), "ancho": (-4., -1., 2.), "doble": tuple(np.log([1., 2.5, 6., 16., 30., 50.]))}[modo]
    for L, G in ((ini, ((1., .7, 0.), (.4, .7, 0.))), (otros, ((.15, 1.5, 0.), (2.5, .4, -1.)))):
        for v, (ft, fa, mueve) in ((v, g) for v in L for g in G):
            x0 = np.array([d["p"] + mueve, np.log(dt * fa), np.clip(np.log(d["tau"] * ft), np.log(.051), np.log(399)), 0., 0. if v is None else np.clip(v, lim[0] + .01, lim[1] - .01)])
            try: q = least_squares(f, x0, x_scale=[1, .3, .3, .05, 1], bounds=([d["p"] - 15, np.log(.05), np.log(.05), -3, lim[0]], [d["p"] + 15, np.log(40), np.log(400), 3, lim[1]]), max_nfev=80)
            except Exception: continue
            if best is None or q.cost < best.cost: best = q
    if best is None: return None
    J = best.jac if modo != "fijo" else best.jac[:, :4]; return dict(chi=float(2 * best.cost), x=[float(v) for v in best.x], err=float(np.sqrt(np.linalg.pinv(J.T @ J)[-1, -1])), n=int(Y.size - 2 * len(nu) - 4), par=dict(libre=5, fijo=4, ancho=5, doble=5 + len(nu))[modo], curva=[m.round(3).tolist() for m in piezas(best.x)] if d.get("curva") else None)

def uno(a):
    n, dm = a; d = preparar(n, dm)
    if len(d["k"]) < 4: return dict(nombre=n, bandas=len(d["k"]))
    r = {m: ajustar(d, m) for m in ("libre", "fijo", "ancho", "doble")}; return dict(nombre=n, bandas=len(d["k"]), k=d["k"], **r)

def calibra(a):
    """Pulsos fabricados desde lo ajustado, con -4 exacto y ruido real de cada banda: de un solo pulso y de dos. Que mide un pulso con exponente libre?"""
    r, dm = a; n = r["nombre"]; d = preparar(n, dm); z = np.load(f"bandas_cat2/{n}.npz"); rng = np.random.default_rng(int(z["p"]) + len(n) * 7 + int(dm * 10)); o = {}
    for m in ("fijo", "doble"):
        q = ajustar(dict(d, curva=1), m); Y = []
        for c, k in zip(q["curva"], d["k"]): y = z["B"][k][z["off"]].astype(float); y = (y - y.mean()) / y.std(); Y.append(np.array(c) + np.resize(np.roll(y, rng.integers(len(y))), len(c)))
        e = dict(d, Y=np.array(Y)); l, f = ajustar(e, "libre"), ajustar(e, "fijo"); g = max(1, l["chi"] / l["n"]); o[m] = [l["x"][4], l["err"] * g ** .5, (f["chi"] - l["chi"]) / g]
    return dict(nombre=n, **o)

def control(a):
    """Control de H9: pulsos SENCILLOS con el exponente medido (raros de verdad). Los arregla el de dos pulsos? Tres veces por estallido."""
    r, dm = a; n = r["nombre"]; d = preparar(n, dm); z = np.load(f"bandas_cat2/{n}.npz"); rng = np.random.default_rng(int(dm * 10) + int(z["p"])); q = ajustar(dict(d, curva=1), "libre"); o = []
    for _ in range(3):
        Y = []
        for c, k in zip(q["curva"], d["k"]): y = z["B"][k][z["off"]].astype(float); y = (y - y.mean()) / y.std(); Y.append(np.array(c) + np.resize(np.roll(y, rng.integers(len(y))), len(c)))
        e = dict(d, Y=np.array(Y)); f = {m: ajustar(e, m)["chi"] for m in ("libre", "fijo", "ancho", "doble")}; g = max(1, f["libre"] / q["n"]); o.append([(f[m] - f["libre"]) / g for m in ("fijo", "ancho", "doble")])
    return dict(nombre=n, pruebas=o)

if __name__ == "__main__":
    C = leer_catalogo(); dm = lambda n: float(C[n][0]["dm_fitb"])
    if "--calibrar" in sys.argv:
        L = [r for r in json.load(open(f"ley2_candidatos{SUF}.json")) if r.get("libre")]
        with ProcessPoolExecutor(4) as X: json.dump(list(X.map(calibra, [(r, dm(r["nombre"])) for r in L], chunksize=2)), open(f"ley2_calibracion{SUF}.json", "w"), separators=(",", ":"))
    elif "--control" in sys.argv:
        L = [r for r in json.load(open(f"ley2_candidatos{SUF}.json")) if r.get("libre") and (r["fijo"]["chi"] - r["libre"]["chi"]) / max(1, r["libre"]["chi"] / r["libre"]["n"]) > 16]
        with ProcessPoolExecutor(4) as X: json.dump(list(X.map(control, [(r, dm(r["nombre"])) for r in L])), open(f"ley2_control{SUF}.json", "w"), separators=(",", ":"))
    else:
        N = [r["nombre"] for r in json.load(open(f"ley2_medidas{SUF}.json")) if r["leyes"] and r["leyes"]["err"] <= 1]
        with ProcessPoolExecutor(4) as X: json.dump(list(X.map(uno, [(n, dm(n)) for n in N], chunksize=2)), open(f"ley2_candidatos{SUF}.json", "w"), separators=(",", ":"))

"""Los dos estallidos que no siguen el -4, vistos de cerca. OJO: escrito DESPUES de ver los datos; es exploracion, no confirmacion.
1. De uno a cuatro pulsos con el mismo eco y el mismo ancho propio, alturas >= 0 libres en cada banda, con exponente libre o fijo en -4.
2. El eco de cada banda medido por separado, sin suponer ninguna ley (comparten llegada, ancho propio y correccion de dispersion).
Uso: python3 dos_raros.py   (escribe dos_raros.json y two_bursts.png)"""
import itertools, json, numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import least_squares, nnls
from ley2_candidatos import preparar, pulso, OS, K
from comparar_catalogo import leer_catalogo
RAROS = ["FRB20210922E", "FRB20200401B"]; PATRON = "FRB20210415C"; S = [1., 2., 3.5, 5., 7.4, 11., 18.]
# PATRON: la pieza patron, que Pop y otros midieron por su cuenta (arXiv:2610.34848): -3.95 +- 0.07 y -4.14 +- 0.08. No entra en la cuenta de los 266.

SALIDAS = ((1., .7, 0.), (.35, .4, -.5), (2., .4, -2.5))      # cola y ancho de partida, y cuanto se adelanta la llegada. Las dos ultimas son del 1 ene 2027: con la primera sola, 3 de los 720 golpes fabricados del duelo se quedaban cortos (ver HIPOTESIS.md)

def ajuste(d, n, modo, seps):
    nu, Y = d["nu"], d["Y"]; N, m = Y.shape; h = d["dt"] / OS; tf = (np.arange(m * OS) - (OS - 1) / 2) * h; dd = K * (1 / nu ** 2 - 1 / 600 ** 2); e = {"libre": 1, "fijo": 0, "suelto": N}[modo]; b = 3 + (e if modo == "suelto" else 1 + e)
    def lt(q): return q[3:3 + N] if modo == "suelto" else q[3] + (q[4] if e else -4.) * np.log(nu / 600)
    def mod(q, todo=False):
        M, H, l = [], [], lt(q)
        for i in range(N):
            t0 = q[0] + dd[i] * q[2]; A = np.array([pulso(tf, h, t, np.clip(np.exp(q[1]), .03, 300), np.clip(np.exp(l[i]), .02, 2000), d["borron"][i]) for t in [t0] + [t0 + np.exp(v) for v in q[b:]]] + [np.ones(m), -np.ones(m)]).T
            c = nnls(A, Y[i])[0]; M.append(A @ c); H.append(c[:n])
        return (np.array(M), np.array(H)) if todo else np.array(M)
    k, best = n - 1, None
    for a0 in ((-1.8, -3.5) if modo != "fijo" else (-4.,)):
        for s, (ft, fa, mueve) in itertools.product(seps, SALIDAS):
            lt0 = np.log(np.clip(d["tau"] * ft, .06, 390)); eco = [np.clip(lt0 + a0 * np.log(nu / 600), np.log(.06), np.log(390))] if modo == "suelto" else [lt0] + [a0] * e
            x0 = np.r_[d["p"] + mueve, np.log(d["dt"] * fa), 0., np.hstack(eco), np.log(s)]; u = b - 3; lo, hi = (np.full(u, np.log(.05)), np.full(u, np.log(400.)))
            if modo == "libre": lo[1], hi[1] = -12, 8
            q = least_squares(lambda q: np.r_[(Y - mod(q)).ravel(), q[2] / .5], x0, x_scale=np.r_[1, .3, .05, np.full(u, .3), np.full(k, .2)], bounds=(np.r_[d["p"] - 15, np.log(.05), -3, lo, np.full(k, np.log(.5))], np.r_[d["p"] + 15, np.log(40), 3, hi, np.full(k, np.log(60))]), max_nfev=80)
            if best is None or q.cost < best.cost: best = q
    M, H = mod(best.x, True); par = b + k + N * (n + 1); gl = Y.size - par; chi = 2 * best.cost; er = np.sqrt(np.diag(np.linalg.pinv(best.jac.T @ best.jac)) * max(1, chi / gl)); x = best.x
    o = dict(pulsos=n, modo=modo, chi2=round(float(chi), 1), gl=gl, BIC=round(float(chi) + par * np.log(Y.size), 1), separacion_ms=np.sort(np.exp(x[b:])).round(2).tolist(), ancho_ms=round(float(np.exp(x[1])), 2), altura_2o=(H[:, 1] / H[:, 0].clip(1e-9)).round(3).tolist() if n == 2 else None, curva=M.round(3).tolist(), alturas=H.tolist(), x=x.tolist())
    if modo == "libre": o |= dict(alfa=round(float(x[4]), 3), err=round(float(er[4]), 3))
    if modo == "suelto": o |= dict(eco_ms=np.exp(x[3:3 + N]).round(3).tolist(), err_rel=er[3:3 + N].round(3).tolist())
    else: o |= dict(tau600=round(float(np.exp(x[3])), 3))
    return o

def leer(nom, dm): return preparar(("patron_" if nom == PATRON else "") + nom, dm)      # la pieza patron va con otro nombre para no contarse entre los 450

def uno(a): nom, dm, n, modo, seps = a; return nom, ajuste(leer(nom, dm), n, modo, seps)

def dibujar(o, D):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; from matplotlib.lines import Line2D
    INK, SOFT, BLUE, RED, G = "#12193a", "#565b7a", "#1f3fc4", "#d11f2f", "#a9acbd"; plt.rcParams.update({"font.family": ["Inter", "DejaVu Sans"], "text.color": INK, "axes.edgecolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "font.size": 13})
    f = plt.figure(figsize=(16, 13.9), facecolor="white"); f.text(.05, .963, "Two CHIME bursts whose tail does not seem to follow ν⁻⁴", fontsize=27, weight="bold"); f.text(.05, .937, "Public Catalog 2 intensity data, eight bands, 0.983 ms samples. Error bars are 1σ, scaled by the residual scatter.", fontsize=15, color=SOFT)
    for j, (nom, n, nota) in enumerate(((RAROS[0], 1, "one pulse"), (RAROS[1], 2, "two pulses, about 7 ms apart"), (PATRON, 1, "one pulse (reference)"))):
        L, F, U = (o[f"{nom} {n} {m}"] for m in ("libre", "fijo", "suelto")); nu, Y, dt = D[nom]["nu"], D[nom]["Y"], D[nom]["dt"]; x, w = .068 + j * .32, .262; assert n == 1 or abs(L["separacion_ms"][0] - 7.4) < .2      # con este metodo; con la hora exacta de cada canal sale de 6.7 a 7.0 (aparte.py)
        f.text(x, .897, "FRB " + nom[3:], fontsize=20, weight="bold"); f.text(x, .875, f"α = −{-L['alfa']:.2f} ± {L['err']:.2f}, {nota}", fontsize=14.5)
        a = f.add_axes([x, .615, w, .225]); t, e, g = np.array(U["eco_ms"]), np.array(U["err_rel"]), np.geomspace(400, 800, 50)
        a.plot(g, F["tau600"] * (g / 600) ** -4, "--", color=RED, lw=2.2); a.plot(g, L["tau600"] * (g / 600) ** L["alfa"], color=BLUE, lw=2.2); a.errorbar(nu, t, yerr=[t - t * np.exp(-e), t * np.exp(e) - t], fmt="o", color=INK, ms=7, lw=1.6, zorder=5)
        a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(395, 815); a.set_ylim(.35, 60); a.set_xticks([400, 500, 600, 700, 800], ["400", "500", "600", "700", "800"]); a.set_yticks([.5, 1, 2, 5, 10, 20, 50], ["0.5", "1", "2", "5", "10", "20", "50"]); a.minorticks_off(); [a.spines[k].set_visible(False) for k in ("top", "right")]; a.grid(color="#e8e9f0", lw=.8); a.set_xlabel("frequency, MHz", color=SOFT); a.text(.985, .9, "tail length, ms", transform=a.transAxes, ha="right", fontsize=13, color=SOFT)
        b = f.add_axes([x, .115, w, .435]); v = 76 if nom == PATRON else 36; tt = (np.arange(Y.shape[1]) - int(np.argmax(Y.sum(0)))) * dt
        for i in range(len(nu)):
            l, r = np.array(L["curva"][i]), np.array(F["curva"][i]); z = l[:6].min(); s = l.max() - z; y0 = i * 1.12; b.step(tt, (Y[i] - z) / s + y0, where="mid", color=G, lw=1.5); b.plot(tt, (r - z) / s + y0, "--", color=RED, lw=1.7); b.plot(tt, (l - z) / s + y0, color=BLUE, lw=1.7); b.text(v * .985, y0 + .42, f"{nu[i]:.0f} MHz", ha="right", fontsize=12.5, color=SOFT)
        b.set_xlim(-v / 3.6, v); b.set_ylim(-.3, 9.2); b.set_yticks([]); [b.spines[k].set_visible(False) for k in ("top", "right", "left")]; b.set_xlabel("time, ms", color=SOFT)
    f.legend(handles=[Line2D([], [], marker="o", color=INK, lw=0, ms=8, label="tail measured in each band"), Line2D([], [], color=G, lw=2.4, label="data"), Line2D([], [], color=BLUE, lw=2.4, label="index free"), Line2D([], [], color=RED, ls="--", lw=2.4, label="index fixed at −4, same number of pulses")], loc="lower left", bbox_to_anchor=(.055, .043), ncol=4, frameon=False, fontsize=14, columnspacing=2.4)
    f.text(.06, .012, "Bands share arrival time, intrinsic width and dispersion correction. Exploratory analysis, not yet checked by anyone else.\nFor the reference burst, Pop et al. (arXiv:2610.34848) give −3.95 ± 0.07 and −4.14 ± 0.08.", fontsize=13, color=SOFT, linespacing=1.35); f.savefig("two_bursts.png", dpi=130)

if __name__ == "__main__":
    C = leer_catalogo(); dm = lambda n: float(C[n][0]["dm_fitb"]); T = [(n, dm(n), 1, m, [()]) for n in RAROS + [PATRON] for m in ("libre", "fijo", "suelto")] + [(RAROS[1], dm(RAROS[1]), 2, "suelto", [(7.4,)])]
    for n in RAROS: T += [(n, dm(n), 2, m, [(s,) for s in S]) for m in ("libre", "fijo")] + [(n, dm(n), 3, m, list(itertools.combinations(S, 2))[u::3]) for m in ("libre", "fijo") for u in range(3)]
    o = {}
    with ProcessPoolExecutor(4) as X:
        for n, r in X.map(uno, T):
            if (c := f"{n} {r['pulsos']} {r['modo']}") not in o or r["chi2"] < o[c]["chi2"]: o[c] = r
    for c, r in o.items(): print(c, {k: v for k, v in r.items() if k not in ("curva", "alturas", "x", "pulsos", "modo", "altura_2o", "err_rel")})
    dibujar(o, {n: leer(n, dm(n)) for n in RAROS + [PATRON]}); json.dump({c: {k: v for k, v in r.items() if k not in ("curva", "alturas", "x")} for c, r in o.items()}, open("dos_raros.json", "w"), indent=0)

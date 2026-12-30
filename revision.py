"""Revision del trabajo con otro metodo, como quien vuelve a medir la pieza con otro instrumento.
 1) Pieza patron: FRB20210415C, cuyo exponente del eco ya publico otro grupo (arXiv:2610.34848: -3.95 +- 0.07 y -4.14 +- 0.08).
 2) Ley 2 otra vez en los mismos 15 estallidos con un ajuste escrito aparte: formula cerrada del pulso con eco, ruido medido en cada banda
    y una sola correccion de dispersion para todas las bandas (leyes.py deja libre la llegada de cada banda).
 3) FRB20181104C: los dos pulsos contra las curvas que ajusto CHIME en su Catalogo 1 (2021) y en su Catalogo 2.
Uso: python revision.py --bajar   (una vez: baja tres archivos publicos de CHIME y guarda revision.npz)
     python revision.py           (mide y dibuja: revision.json, revision.png)"""
import json, os, subprocess, sys, tempfile, numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import curve_fit, least_squares
from scipy.special import erfcx
from leyes import NU, ajustar_eco
V = "https://cadc-west-01.canfar.net/vault/files/AstroDataCitationDOI/CISTI.CANFAR/"
C2 = V + "25.0066/data/dynamic_spectra/data/%s_stokesi_dynamic_spectrum.h5"; C1 = V + "21.0007/data/waterfalls/data/%s_waterfall.h5"

def bajar():
    import h5py, warnings; warnings.filterwarnings("ignore"); out = {}
    with tempfile.TemporaryDirectory() as T:
        J = [(C2 % "FRB20210415C", T + "/a.h5"), (C2 % "FRB20181104C", T + "/b.h5"), (C1 % "FRB20181104C", T + "/c.h5")]
        P = [subprocess.Popen(["curl", "-sSfL", "--retry", "3", "-m", "200", "-o", f, u]) for u, f in J]; assert not any(p.wait() for p in P)
        f = h5py.File(T + "/a.h5"); d = f["data"][:].astype(float); d[~f["flag"][:]] = np.nan; fr = f["index_map/freqs"][:]; g = f["good_freq"][:] & (np.isfinite(d).mean(1) > .9)
        p = int(np.nansum(d[g], 0).argmax()); off = np.r_[0:p - 12, p + 75:d.shape[1]]; sd = np.nanstd(d[:, off], 1); g &= np.isfinite(sd) & (sd > 0); q = np.nan_to_num((d - np.nanmean(d[:, off], 1, keepdims=True)) / np.where(g, sd, 1)[:, None])
        B = np.array([q[g & (abs(fr - c) < 25)].sum(0) for c in NU]); B -= B[:, off].mean(1, keepdims=True); out.update(patron=(B / B[:, off].std(1, keepdims=True)).astype("f4"), dt_ms=float(f.attrs["res_time"]) * 1e3)
        f = h5py.File(T + "/b.h5"); d = np.where(f["flag"][:], f["data"][:], np.nan).astype(float); g = f["good_freq"][:] & np.isfinite(d).all(1); out.update(c2=d[g].sum(0), c2_modelo=f["model"][:].astype(float)[g].sum(0))
        f = h5py.File(T + "/c.h5")["frb"]; d = f["wfall"][:].astype(float); g = np.isfinite(d).all(1) & (np.nan_to_num(d) != 0).any(1); out.update(c1=d[g].sum(0), c1_modelo=f["model_wfall"][:].astype(float)[g].sum(0))
    np.savez_compressed("revision.npz", **out)

def ajuste(B, dt, a0, tau0, nu=NU, largo=60):
    """Exponente del eco: gaussiana con cola exponencial, amplitud y fondo libres por banda, ancho comun y una correccion de dispersion (dDM, +-0.5)."""
    nu = np.array(nu, float); p = int(np.nansum(B, 0).argmax()); w = slice(max(0, p - 15), p + largo); t = (np.arange(B.shape[1]) * dt)[w]; Y, K = [], []
    for k, y in enumerate(B):
        off = np.r_[y[:max(0, p - 25)], y[p + largo + 15:]]; s = off.std()
        if s > 0 and np.isfinite(s) and (q := (y - off.mean()) / s)[p - 1:p + 8].sum() / 3 >= 5: Y.append(q[w]); K.append(k)
    if len(K) < 4: return None
    Y, K = np.array(Y), np.array(K); tf = np.repeat(t, 5) + np.tile((np.arange(5) - 2) / 5 * dt, len(t))
    def pulso(t0, s, tau):
        z = (s / tau - (tf - t0) / s) / 2 ** .5; g = -.5 * ((tf - t0) / s) ** 2; v = np.where(z > 0, np.exp(g) * erfcx(np.maximum(z, 0)), 0); n = z <= 0
        v[n] = 2 * np.exp(np.clip(s * s / (2 * tau * tau) - (tf[n] - t0) / tau, -700, 50)) - np.exp(g[n]) * erfcx(-z[n]); return v.reshape(-1, 5).mean(1)
    def res(q):
        R = []
        for k, y in zip(K, Y):
            v = pulso(q[0] + 4.148808e6 * q[4] * (1 / nu[k] ** 2 - 1 / 600 ** 2), np.exp(q[1]), np.exp(q[2]) * (nu[k] / 600) ** q[3]); A = np.c_[v, np.ones_like(v)]; R.append(y - A @ np.linalg.lstsq(A, y, rcond=None)[0])
        return np.concatenate(R + [[q[4] / .5]])
    r = least_squares(res, [p * dt, np.log(dt * .7), np.log(tau0), a0, 0.], x_scale=[1, .3, .3, 1, .05], bounds=([p * dt - 15, np.log(.05), np.log(.05), -12, -3], [p * dt + 15, np.log(20), np.log(200), 6, 3]), max_nfev=200)
    chi = 2 * r.cost / (Y.size - 2 * len(K) - 5); return dict(alfa=float(r.x[3]), err=float(np.sqrt(np.linalg.pinv(r.jac.T @ r.jac)[3, 3] * max(1, chi))), chi2=float(chi), tau600=float(np.exp(r.x[2])), bandas=len(K))

def uno(d):
    z = np.load(f"curvas_bandas/{d['nombre']}.npz"); t = d["eco"]["tau600"]
    return dict(nombre=d["nombre"], antes=d["eco"]["alfa"], antes_err=d["eco"]["err"], **min((ajuste(z["bandas"].astype(float), float(z["dt_ms"]), a, t * f) for a, f in ((-4, 1), (-1.5, .5), (-7, 2))), key=lambda q: q["chi2"]))

def dos_pulsos(y, dt):
    p = int(y.argmax()); i = np.arange(len(y)); off = np.r_[0:max(1, p - 4), min(len(y) - 1, p + 14):len(y)]; y = (y - y[off].mean()) / y[off].std(ddof=1)
    f = lambda t, a, u, s, b, d, r: sum(h * np.mean([np.exp(-.5 * ((t + z - c) / w) ** 2) for z in np.linspace(-.4, .4, 5)], 0) for h, c, w in ((a, u, s), (b, u + d, r)))
    w = slice(max(0, p - 5), p + 14); q, _ = curve_fit(f, i[w], y[w], [y[p], p + .3, .5, y[p] * .18, 4., 1.3], bounds=([0, p - 2, .1, 0, 2, .3], [np.inf, p + 2, 3, np.inf, 8, 5])); return float(q[4] * dt), y

if __name__ == "__main__":
    if "--bajar" in sys.argv: bajar(); sys.exit()
    Z = np.load("revision.npz"); dt = float(Z["dt_ms"]); P = Z["patron"].astype(float); a = ajustar_eco(P, dt, 37.2 * (400.2 / 600) ** 4); b = ajuste(P, dt, -4, 7.)
    E = [d for d in json.load(open("confirmacion.json"))["estallidos"] if d["fuerza"] >= 15 and d.get("eco")]
    with ProcessPoolExecutor(min(3, os.cpu_count() or 1)) as X: L = list(X.map(uno, E))
    al = np.array([q["alfa"] for q in L]); so = np.sort(al); ic = so[[3, 11]] if len(al) == 15 else so[[0, -1]]      # margen exacto de la mediana con 15 datos: del 4o al 12o valor (96.5%)
    d1, y1 = dos_pulsos(Z["c1"], dt); d2, y2 = dos_pulsos(Z["c2"], dt); R = dict(patron=dict(publicado=[[-3.95, .07], [-4.14, .08]], leyes=[a["alfa"], a["err"]], revision=[b["alfa"], b["err"]]), ley2=dict(mediana=float(np.median(al)), ic95=ic.tolist(), n=len(L), estallidos=L))
    def curvas(c, m):
        p = int(c.argmax()); off = np.r_[0:p - 4, p + 14:len(c)]; c = c - c[off].mean(); m = m - m[off].mean(); return p, c, m, (c - m) / (c - m)[off].std(ddof=1)
    p1, c1, m1, r1 = curvas(Z["c1"], Z["c1_modelo"]); p2, c2, m2, r2 = curvas(Z["c2"], Z["c2_modelo"]); s = slice(2, 8)
    R["dos_pulsos"] = dict(separacion_ms=[round(d1, 2), round(d2, 2)], sin_explicar_cat1=round(float(r1[p1 + 2:p1 + 8].max()), 1), sin_explicar_cat2=round(float(r2[p2 + 2:p2 + 8].max()), 1)); json.dump(R, open("revision.json", "w"), indent=1)
    print({k: v for k, v in R.items() if k != "ley2"}); print("ley 2:", R["ley2"]["mediana"], ic); [print(q["nombre"], round(q["antes"], 2), "->", round(q["alfa"], 2), "±", round(q["err"], 2)) for q in L]
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    INK, SOFT, GRID, PEN, RED, MUTE = "#141b3c", "#4d5273", "#f3dcda", "#1f3fc4", "#cf1f2e", "#b9b3bf"
    plt.rcParams.update({"font.family": "Inter", "font.size": 13, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "xtick.major.size": 0, "ytick.major.size": 0})
    fig, A = plt.subplots(1, 2, figsize=(15, 6.9)); fig.subplots_adjust(left=.02, right=.985, top=.68, bottom=.12, wspace=.1); fig.text(.02, .925, "La revisión: medimos otra vez con otro instrumento", fontsize=25, weight="bold")
    for x, h, q in zip(A, ("Pieza patrón: salió la medida", "El segundo pulso sí está, pero ya lo tenía CHIME"), ("Un estallido que otro grupo ya midió, FRB20210415C.\nNuestros dos métodos dan lo mismo que ellos.", f"FRB20181104C. La curva que CHIME ajustó en 2021 lo incluye;\nla de su tabla nueva (Catálogo 2) se lo salta.")): X0 = x.get_position().x0; fig.text(X0, .82, h, fontsize=17, weight="bold"); fig.text(X0, .725, q, fontsize=13, color=SOFT, linespacing=1.4)
    x = A[0]; F = [("Publicado, forma 1", *R["patron"]["publicado"][0], MUTE), ("Publicado, forma 2", *R["patron"]["publicado"][1], MUTE), ("Nuestro método", *R["patron"]["leyes"], PEN), ("Nuestro segundo método", *R["patron"]["revision"], PEN)]; x.axvline(-4, color=RED, lw=2, ls=(0, (5, 4))); x.text(-3.985, 3.66, "teoría: −4", weight="bold")
    for i, (n, v, e, c) in enumerate(F): x.errorbar(v, 3 - i, xerr=e, fmt="o", ms=12, color=c, lw=3.5); x.text(-4.62, 3 - i, n, va="center", weight="bold"); x.text(-3.72, 3 - i, f"{v:.2f} ± {e:.2f}".replace("-", "−"), va="center", ha="left")
    x.set_xlim(-4.63, -3.5); x.set_ylim(-.6, 3.95); x.set_yticks([]); x.set_xticks([-4.2, -4, -3.8], ["−4.2", "−4", "−3.8"]); x.set_xlabel("exponente del eco")
    x = A[1]; t = (np.arange(len(c2)) - p2) * dt; k = (t > -4.5) & (t < 13); x.fill_between(t[k], 0, c2[k] / c2.max(), color=PEN, alpha=.16, lw=0); x.plot(t[k], c2[k] / c2.max(), color=PEN, lw=3); x.plot(t[k], m2[k] / c2.max(), color=RED, lw=2.6, ls=(0, (5, 3))); x.set_ylim(-.04, 1.05); x.set_yticks([]); x.set_xlabel("tiempo (ms)")
    x.annotate("segundo pulso", (4.1, .215), (5.2, .45), weight="bold", arrowprops=dict(arrowstyle="-", color=INK, lw=1.3)); x.text(1.6, .88, "azul: lo que se midió", color=INK, weight="bold"); x.text(1.6, .8, "rojo: la curva del Catálogo 2", color=INK, weight="bold")
    fig.savefig("revision.png", dpi=150, facecolor="white")

"""FRB20181104C: un segundo pulso debil que la tabla del Catalogo 2 no trae (ahi figura como un solo pulso, sin eco).
NO ES NUEVO: CHIME ya decia en 2021 que tiene dos picos distintos (arXiv:2106.04352, sec. 3.3). Lo encontramos mirando las figuras, sin saberlo. Pruebas:
 1) contra el ruido del mismo archivo; 2) contra los demas estallidos muy fuertes sin eco (si fuera el aparato, se repetiria);
 3) frecuencias graves contra agudas (si fuera eco, en las graves llegaria mas tarde y mas ancho)."""
import glob, json, os, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from leyes import *
from comparar_catalogo import leer_catalogo
NOM = "FRB20181104C"; INK, SOFT, GRID, PEN, RED, MUTE = "#141b3c", "#4d5273", "#f3dcda", "#1f3fc4", "#cf1f2e", "#b9b3bf"
S = leer_catalogo(); z = np.load(f"curvas_bandas/{NOM}.npz"); x = z["x"]; p = int(x.argmax()); dt = float(z["dt_ms"]); B = z["bandas"].astype(float); rng = np.random.default_rng(0)
off = lambda y, q: np.r_[y[:max(0, q - 20)], y[q + 40:]]; O = {}
for f in sorted(glob.glob("curvas_bandas/*.npz") + glob.glob("curvas/*.npz")):
    n = os.path.basename(f)[:-4]; y = np.load(f)["x"]; q = int(y.argmax()); t = S.get(n, [{}])[0].get("scat_time", ""); un = len(S.get(n, [])) == 1
    if n != NOM and un and fuerza(y, "intensidad") >= 50 and t not in ("", "nan") and float(t) == 0: O[n] = y[q - 6:q + 22] / y[q]
def centro(v): i = np.arange(2, 8); return (i * v[2:8]).sum() / v[2:8].sum()
M = {}
for k, s in (("graves", slice(0, 4)), ("agudas", slice(4, 8))): y = B[s].sum(0); b = [centro(y[p:p + 10] + rng.choice(off(y, p), 10)) for _ in range(4000)]; M[k] = dict(centro_ms=float(centro(y[p:p + 10]) * dt), err_ms=float(np.std(b) * dt)); M[k + "_y"] = y[p - 6:p + 22]
R = dict(nombre=NOM, retraso_ms=round(3 * dt, 2), altura=round(float(x[p + 3] / x[p]), 3), veces_ruido=round(float(x[p + 3] / off(x, p).std()), 1), graves=M["graves"], agudas=M["agudas"], comparados=len(O), mayor_en_los_otros=round(max(float(v[9]) for v in O.values()), 3))
print(json.dumps(R)); rd = lambda v: [round(float(q), 3) for q in v]
json.dump(dict(R, dt_ms=dt, curva=rd(x[p - 6:p + 22] / x[p]), otros={n: rd(v) for n, v in O.items()}), open("segundo_pulso.json", "w"))
plt.rcParams.update({"font.family": "Inter", "font.size": 12, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "xtick.major.size": 0, "ytick.major.size": 0})
fig, A = plt.subplots(1, 3, figsize=(15, 6.3)); fig.subplots_adjust(left=.03, right=.985, top=.69, bottom=.12, wspace=.12); t = np.arange(-6, 22) * dt; w = x[p - 6:p + 22] / x[p]
fig.text(.02, .93, f"Los dos pulsos de {NOM}", fontsize=25, weight="bold"); fig.text(.02, .877, "CHIME ya lo reportó en 2021; su tabla nueva (Catálogo 2) lo trae como un solo pulso", fontsize=14, color=SOFT)
for a, h, q in zip(A, ("1. Un segundo pulso, 3 milésimas después", "2. A los otros no les pasa", "3. No parece eco"), (f"Mide el {R['altura']*100:.0f}% del primero y sobresale\n{R['veces_ruido']:.0f} veces sobre el ruido", f"En gris, los otros {len(O)} estallidos muy fuertes\ny sin eco, medidos con el mismo aparato", "Un eco llegaría más tarde en las notas graves.\nAquí llega al mismo tiempo")):
    X0 = a.get_position().x0; fig.text(X0, .8, h, fontsize=15.5, weight="bold"); fig.text(X0, .725, q, fontsize=12, color=SOFT, linespacing=1.4); a.set_xlabel("tiempo después del pulso principal (ms)"); a.set_yticks([])
a = A[0]; a.fill_between(t, 0, w, where=(t > 1.5) & (t < 9), color=RED, alpha=.25, lw=0); a.plot(t, w, color=PEN, lw=2.6); a.annotate("segundo pulso", (3 * dt, w[9]), (6.5, .42), weight="bold", arrowprops=dict(arrowstyle="-", color=INK, lw=1.2)); a.set_ylim(-.05, 1.05)
a = A[1]; [a.plot(t, v, color=MUTE, lw=1.4) for v in O.values()]; a.plot(t, w, color=PEN, lw=2.8); a.set_ylim(-.05, .3); a.set_xlim(.9, 14); a.text(4.2, .185, NOM, weight="bold")
a = A[2]
for k, c, u, l in (("graves", RED, .32, "graves (400 a 600 MHz)"), ("agudas", PEN, 0, "agudas (600 a 800 MHz)")): y = M[k + "_y"]; a.plot(t, y / y[4:9].max() + u, color=c, lw=2.4); a.text(8.2, u + .1, l, weight="bold")
a.set_ylim(-.05, .72); a.set_xlim(.9, 20); a.axvline(3 * dt, color=INK, lw=1.2, ls=(0, (4, 4)))
fig.savefig("segundo_pulso.png", dpi=150, facecolor="white")

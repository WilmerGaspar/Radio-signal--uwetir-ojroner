import json, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from frb_takens import *
from analizar import load
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": GRID, "font.family": "DejaVu Sans"})
r = json.load(open("resultados.json")); p = np.load("puntajes.npz")
# ejemplo elegido por regla: S/N clasico mediano entre los que el lazo detecta
dts = np.array([float(np.load(f"curvas/{n}.npz")["dt_ms"]) for n in p["nombres"]])
ok = np.flatnonzero((p["on_lazo"] > r["lazo"]["umbral"]) & (dts < 1)); i = ok[np.argsort(p["on_clasico"][ok])[len(ok) // 2]]
name, on, noise, dt, _ = load(f"curvas/{p['nombres'][i]}.npz")
cols = [("Estallido real", on, BLUE), ("El mismo, con los\npuntos revueltos", np.random.default_rng(3).permutation(on), ORANGE), ("Solo ruido", noise[0], AQUA)]
fig = plt.figure(figsize=(11, 12.4), facecolor="white")
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.4], hspace=.3, wspace=.28, left=.09, right=.97, top=.87, bottom=.385)
fig.text(.09, .965, "¿La figura geométrica reconoce un estallido real de radio?", fontsize=17, weight="bold")
fig.text(.09, .94, f"Ejemplo: {name} (CHIME). Una medida cada 0.983 ms, 32 puntos por ventana.", fontsize=11.5, color=INK2)
lim = (min(c[1].min() for c in cols) - 1, on.max() * 1.08)
for j, (t, x, c) in enumerate(cols):
    a = fig.add_subplot(gs[0, j]); a.plot(np.arange(W) * dt, x, color=c, lw=2, marker="o", ms=5, mec="white", mew=1)
    a.set_ylim(*lim); a.set_title(t, fontsize=13, weight="bold", loc="left", pad=8); a.set_xlabel("tiempo (ms)"); a.grid(axis="y", color=GRID, lw=1)
    if j == 0: a.set_ylabel("1. Señal\n(veces sobre el ruido)")
    b = fig.add_subplot(gs[1, j]); z = zscore(x)
    b.plot(z[:-1], z[1:], color=c, lw=2, marker="o", ms=7, mec="white", mew=1.4, solid_joinstyle="round")
    b.set_aspect("equal"); L = np.abs(np.concatenate([zscore(q[1]) for q in cols])).max() * 1.1; b.set_xlim(-2.4, L); b.set_ylim(-2.4, L)
    b.grid(color=GRID, lw=1); b.set_axisbelow(True); b.set_xlabel("medida de ahora")
    if j == 0: b.set_ylabel("2. Figura de Takens\n(la medida siguiente)")
    for q in (a, b):
        q.spines[["top", "right"]].set_visible(False); q.tick_params(length=0)
h = fig.add_axes([.19, .045, .78, .235]); names = [("clasico", "Filtro clásico\n(suma y compara)"), ("orden", "Geometría:\nfigura alargada"), ("lazo", "Geometría:\ntamaño del lazo")]
for y, (k, lab) in enumerate(names):
    for off, key, c in ((-.17, "detecta", BLUE), (.17, "barajado", ORANGE)):
        v = r[k][key] * 100; h.barh(y + off, v, height=.3, color=c); h.text(max(v, 5) + 1.2, y + off, f"{v:.0f}%", va="center", color=INK, fontsize=12)
h.axvline(5, color=INK2, lw=1.5, ls=(0, (6, 4)), zorder=3); h.text(5.6, -.56, "falsas alarmas permitidas: 5%", color=INK2, fontsize=10, va="center")
h.set_yticks(range(3), [n[1] for n in names]); h.tick_params(length=0, axis="both"); [t.set_color(INK) for t in h.get_yticklabels()]
h.set_ylim(2.55, -.75); h.set_xlim(0, 108); h.set_xticks(range(0, 101, 20), [f"{v}%" for v in range(0, 101, 20)]); h.grid(axis="x", color=GRID, lw=1); h.set_axisbelow(True)
h.spines[["top", "right", "bottom"]].set_visible(False)
h.set_title(f"3. Cuántos de {len(p['nombres'])} estallidos reales detecta cada método", fontsize=13, weight="bold", loc="left", pad=36, x=-.128)
h.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=BLUE), plt.Rectangle((0, 0), 1, 1, color=ORANGE)], labels=["Estallido real", "Mismos puntos, revueltos en el tiempo"], loc="lower left", bbox_to_anchor=(-.138, .99), ncol=2, frameon=False, fontsize=11)
fig.savefig("resultado.png", dpi=170)
print(name, "S/N clasico", round(float(p["on_clasico"][i]), 1), "lazo", round(float(p["on_lazo"][i]), 2))

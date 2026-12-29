"""Dibuja los estallidos separables (>= 8 puntos, conteo seguro): picos del agente contra subpulsos oficiales."""
import json, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from comparar_catalogo import subpulsos
INK, G2, GR, B, O = "#191919", "#666666", "#e4e4e4", "#257de0", "#f47230"
plt.rcParams.update({"font.size": 10.5, "text.color": INK, "xtick.color": G2, "ytick.color": G2, "axes.edgecolor": GR, "axes.labelcolor": G2})
S = subpulsos(); R = [d for d in json.load(open("prueba_multiples.json")) if d["catalogo"] > 1 and d["seguro"] and d["esperado"] > 1]
R.sort(key=lambda d: (d["agente"] != d["esperado"] or not d["en_su_sitio"], d["agente"] == 1, -d["fuerza"]))
fig, A = plt.subplots(3, 4, figsize=(13, 10.2)); fig.subplots_adjust(left=.045, right=.985, top=.83, bottom=.06, hspace=.55, wspace=.2)
for a, d in zip(A.flat, R):
    DT = d["dt_ms"]; x = np.load(f"curvas_multiples/{d['nombre']}.npz")["x"]; e = np.maximum(gaussian_filter1d(x - np.median(x), 2), 0); p, _ = find_peaks(e / e.max(), height=.30, distance=8)
    s = np.array(S[d["nombre"]]) / DT; f = gaussian_filter1d(x, 1); pos = np.arange(len(x))      # alinea los tiempos oficiales con la curva
    o = max(np.arange(max(0, e.argmax() - s[-1] - 4), min(len(x) - s[-1] - 1, e.argmax() + 4), .25), key=lambda q: np.interp(q + s, pos, f).sum())
    c = o + s[-1] / 2; h = max(28, s[-1] / 2 + 18); i, j = int(max(0, c - h)), int(min(len(x), c + h)); t = (np.arange(i, j) - i) * DT
    a.plot(t, x[i:j], color=B, lw=1.8); top = x[i:j].max(); a.plot((p - i) * DT, np.full(len(p), top * 1.13), "v", color=O, ms=9); a.plot((o + s - i) * DT, np.full(len(s), -top * .13), "^", color=INK, ms=7)
    a.set_ylim(-top * .22, top * 1.25); a.set_xlim(t[0], t[-1]); a.set_yticks([]); a.spines[["top", "right", "left"]].set_visible(False); a.tick_params(length=0)
    bien = d["agente"] == d["esperado"] and d["en_su_sitio"]; a.set_title(f"{'✓' if bien else '✗'} {d['nombre']}\nesperado {d['esperado']}, agente {d['agente']}", loc="left", fontsize=11, weight="bold")
    rel = np.interp(o + s, pos, e) / e.max(); d["altura_rel"] = rel.round(2).tolist(); print(d["nombre"], "cat", d["catalogo"], "esp", d["esperado"], "ag", d["agente"], "sep", d["separaciones_ms"], "altura relativa", d["altura_rel"])
for a in A.flat[len(R):]: a.axis("off")
for a in A.flat[max(0, len(R) - 4):len(R)]: a.set_xlabel("tiempo (ms)")
vv = sum(d["agente"] > 1 for d in R); ex = sum(d["agente"] == d["esperado"] and d["en_su_sitio"] for d in R)
fig.text(.045, .96, f"El agente ve que hay varios pulsos en {vv} de {len(R)}, pero los cuenta bien en {ex} de {len(R)}", fontsize=17, weight="bold")
fig.text(.045, .93, "Estallidos reales de CHIME con subpulsos separados 8 puntos o más. \"Esperado\" junta los subpulsos oficiales más pegados que eso.", fontsize=11, color=G2)
fig.legend(handles=[plt.Line2D([], [], color=B, lw=2), plt.Line2D([], [], color=O, marker="v", ls="", ms=9), plt.Line2D([], [], color=INK, marker="^", ls="", ms=7)], labels=["señal", "pico contado por el agente", "subpulso del catálogo oficial (alineado a la curva)"], loc="upper left", bbox_to_anchor=(.038, .92), ncol=3, frameon=False)
fig.savefig("prueba_multiples.png", dpi=140)

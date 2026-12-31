"""Junta las dos tandas de la ley 2 para la pagina (ley2_resumen.json) y las dibuja en espanol y en ingles (ley2_grande.png, ley2_grande_en.png)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from comparar_catalogo import leer_catalogo
from ley2_juntas import lee
from ley2_candidatos import preparar, ajustar
J = json.load(open("ley2_juntas.json"))["juntas"]; A, B = lee(""), lee("_b"); T = {r["nombre"]: r for r in A[0] + B[0]}; C = leer_catalogo(); P = [[r["nombre"], round(r["a1"], 2), round(r["e1"], 2), r["clase"]] for r in T.values()]; Q = []      # clase: ver ley2_juntas.py
for n in ("FRB20210922E", "FRB20200401B"):
    d = preparar(n, float(C[n][0]["dm_fitb"])); d["curva"] = 1; f = ajustar(d, "fijo"); b = []
    for i in (-2, 0): g = max(f["curva"][i]); L = int(45 / d["dt"]); b.append(dict(nu=int(round(d["nu"][i])), y=[round(float(v / g), 3) for v in d["Y"][i][6:L]], m=[round(float(v / g), 3) for v in f["curva"][i][6:L]]))
    Q.append(dict(nombre=n, alfa=round(T[n]["a3"], 1), err=round(T[n]["e3"], 1), dt=d["dt"], bandas=b))
n = J["clases"]; Z = [round(float(v), 2) for v in np.percentile(A[1] + B[1], [2.5, 97.5])]; R = dict(puntos=P, zona=Z, cuenta=n, mediana=J["mediana"], ic95=J["ic95"], candidatos=Q, sin_arreglo=[p[0] for p in P if p[3] == 3])
json.dump(R, open("ley2_resumen.json", "w"), separators=(",", ":")); print(len(P), n, Z, R["sin_arreglo"])
INK, SOFT, PEN, SKY, RED, MUTE = "#141b3c", "#4d5273", "#1f3fc4", "#93a6ea", "#cf1f2e", "#c9c4ce"
plt.rcParams.update({"font.family": "Inter", "font.size": 13, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "xtick.major.size": 0, "ytick.major.size": 0})
med = f"−{abs(J['mediana']):.1f}"; ab = n[1] + n[2] + n[3]
TX = dict(es=(f"El eco en {len(P)} estallidos", ("La mayoría sigue la ley", f"El del medio da {med}; la teoría, −4 (rojo). Gris:\ndonde caen pulsos sencillos fabricados con −4."), (f"{ab} no caben en un pulso con −4", "Puede que varios sean dos pulsos tan pegados\nque se ven como uno."), ("El candidato más claro: FRB20210922E", "Su nota aguda se apaga más tarde y la grave\nmás pronto de lo que manda la ley (rojo)."),
    "exponente del eco (cada punto, un estallido)", (f"{n[3]} no se explican (2 en el límite)", f"{n[1]}: dos pulsos, claramente mejor", f"{n[2]}: no se puede decir", f"{n[0]} caben en −4"), ("aguda", "grave"), "tiempo (ms). Azul: medido", "ley2_grande.png"),
  en=(f"The echo in {len(P)} bursts", ("Most follow the law", f"The median is {med}; theory says −4 (red). Grey:\nwhere simulated single pulses with −4 fall."), (f"{ab} do not fit one pulse with −4", "Several may be two pulses so close together\nthat they look like one."), ("The clearest candidate: FRB20210922E", "Its high band fades later, and its low band\nsooner, than the −4 law allows (red)."),
    "scattering index (each dot is one burst)", (f"{n[3]} unexplained (2 of them marginal)", f"{n[1]}: two components clearly better", f"{n[2]}: ambiguous", f"{n[0]} consistent with −4"), ("high", "low"), "time (ms). Blue: measured", "ley2_grande_en.png"))
for tit, *H, ex, ley, nota, tie, sale in TX.values():
    fig = plt.figure(figsize=(16, 8.2)); fig.text(.02, .935, tit, fontsize=26, weight="bold"); X = [fig.add_axes([.02, .1, .31, .6]), fig.add_axes([.365, .06, .27, .66]), fig.add_axes([.68, .42, .3, .28]), fig.add_axes([.68, .1, .3, .28])]
    for x, (h, q) in zip((.02, .365, .68), H): fig.text(x, .835, h, fontsize=17, weight="bold"); fig.text(x, .745, q, fontsize=13, color=SOFT, linespacing=1.4)
    a = X[0]; a.axvspan(*Z, color=MUTE, alpha=.45, lw=0); a.axvline(-4, color=RED, lw=2.4); N = {}
    for p in sorted(P, key=lambda p: (p[3] != 3, p[1])): k = round(np.clip(p[1], -8, 1) / .25); N[k] = N.get(k, 0) + 1; a.plot(k * .25, N[k], "o", color=RED if p[3] == 3 else PEN, ms=8, mec="white", mew=.8)
    a.set_ylim(0, max(N.values()) + 1.5); a.set_yticks([]); a.set_xticks([-8, -6, -4, -2, 0, 1], ["≤ −8", "−6", "−4", "−2", "0", "≥ 1"]); a.set_xlabel(ex)
    a = X[1]; W = 19; cs = [3] * n[3] + [1] * n[1] + [2] * n[2] + [0] * n[0]; a.set_xlim(-.3, W + .2); a.set_ylim(-6.6, 14.2); a.axis("off"); a.set_aspect("equal", anchor="NW"); col = (MUTE, PEN, SKY, RED)
    for i, k in enumerate(cs): a.add_patch(plt.Rectangle((i % W, 13 - i // W), .82, .82, color=col[k], lw=0))
    for i, (c, t) in enumerate(zip((RED, PEN, SKY, MUTE), ley)): a.add_patch(plt.Rectangle((0, -2 - i * 1.4), .95, .95, color=c, lw=0)); a.text(1.6, -1.52 - i * 1.4, t, va="center")
    for a, b, t0 in zip(X[2:], Q[0]["bandas"], nota): t = np.arange(len(b["y"])) * Q[0]["dt"]; a.plot(t, b["y"], color=PEN, lw=2.6); a.plot(t, b["m"], color=RED, lw=2.4, ls=(0, (5, 3))); a.set_yticks([]); a.text(t[-1], .8, f"{t0}, {b['nu']} MHz", ha="right", weight="bold"); a.set_ylim(-.12, 1.25)
    X[2].set_xticks([]); X[3].set_xlabel(tie); fig.savefig(sale, dpi=140, facecolor="white"); plt.close(fig)

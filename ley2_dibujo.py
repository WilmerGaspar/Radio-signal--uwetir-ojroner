"""Junta los resultados de la ley 2 en grande para la pagina (ley2_resumen.json) y los dibuja (ley2_grande.png)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from comparar_catalogo import leer_catalogo
from ley2_candidatos import preparar, ajustar
S = json.load(open("ley2_grande.json")); M = {r["nombre"]: r for r in json.load(open("ley2_medidas.json"))}; T = [r for r in json.load(open("ley2_candidatos.json")) if r.get("libre")]; K = json.load(open("ley2_calibracion.json")); C = leer_catalogo()
P = []
for r in T:
    c = max(1, r["libre"]["chi"] / r["libre"]["n"]); d = {m: (r[m]["chi"] - r["libre"]["chi"]) / c for m in ("fijo", "ancho", "doble")}      # 0 cabe en -4; 1 se arregla con otro pulso o con el ancho; 2 no se arregla
    P.append([r["nombre"], round(M[r["nombre"]]["leyes"]["alfa"], 2), round(M[r["nombre"]]["leyes"]["err"], 2), 0 if d["fijo"] <= 16 else 1 if min(d["doble"], d["ancho"]) <= 9 else 2])
fab = [p[0]["alfa"] for r in M.values() for p in r.get("fabricado", {}).get("-4.0", []) if p[0] and p[0]["err"] <= 1]; Q = []
for n in ("FRB20210922E", "FRB20200401B"):
    d = preparar(n, float(C[n][0]["dm_fitb"])); d["curva"] = 1; f = ajustar(d, "fijo"); r = next(t for t in T if t["nombre"] == n)["libre"]; b = []
    for i in (-2, 0): g = max(f["curva"][i]); L = int(45 / d["dt"]); b.append(dict(nu=int(round(d["nu"][i])), y=[round(float(v / g), 3) for v in d["Y"][i][6:L]], m=[round(float(v / g), 3) for v in f["curva"][i][6:L]]))
    Q.append(dict(nombre=n, alfa=round(r["x"][4], 1), err=round(r["err"] * max(1, r["chi"] / r["n"]) ** .5, 1), dt=d["dt"], bandas=b))
n = [sum(p[3] == k for p in P) for k in (0, 1, 2)]; R = dict(puntos=P, zona=[round(float(v), 2) for v in np.percentile(fab, [2.5, 97.5])], cuenta=n, mediana=S["mediana"], ic95=S["ic95"], candidatos=Q, sin_arreglo=[p[0] for p in P if p[3] == 2], fabricados=dict(un_pulso=sum(k["fijo"][2] > 16 for k in K), dos_pulsos=sum(k["doble"][2] > 16 for k in K), n=len(K)))
json.dump(R, open("ley2_resumen.json", "w"), separators=(",", ":")); print(len(P), n, R["zona"], R["fabricados"], R["sin_arreglo"], [(q["nombre"], q["alfa"], q["err"], [b["nu"] for b in q["bandas"]]) for q in Q])
INK, SOFT, GRID, PEN, RED, MUTE = "#141b3c", "#4d5273", "#f3dcda", "#1f3fc4", "#cf1f2e", "#b9b3bf"
plt.rcParams.update({"font.family": "Inter", "font.size": 13, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "xtick.major.size": 0, "ytick.major.size": 0})
fig = plt.figure(figsize=(16, 8.2)); fig.text(.02, .935, f"El eco en {len(P)} estallidos más", fontsize=26, weight="bold"); A = [fig.add_axes([.02, .1, .31, .6]), fig.add_axes([.365, .1, .27, .6]), fig.add_axes([.68, .42, .3, .28]), fig.add_axes([.68, .1, .3, .28])]
for x, h, q in ((.02, "La mayoría sigue la ley", f"El del medio da −{abs(S['mediana']):.1f}. Zona gris: donde caen\npulsos sencillos fabricados con −4."), (.365, f"{n[1] + n[2]} no caben en un pulso sencillo", f"{n[1]} se arreglan si son dos pulsos pegados.\n{n[2]} no se arreglan ni así."), (.68, "El candidato más claro: FRB20210922E", "Su nota aguda se apaga más tarde y la grave\nmás pronto de lo que manda la ley (rojo).")): fig.text(x, .835, h, fontsize=17, weight="bold"); fig.text(x, .745, q, fontsize=13, color=SOFT, linespacing=1.4)
a = A[0]; a.axvspan(*R["zona"], color=MUTE, alpha=.35, lw=0); a.axvline(-4, color=RED, lw=2.4); H = {}
for p in sorted(P, key=lambda p: p[1]): v = np.clip(p[1], -8, 1); k = round(v / .25); H[k] = H.get(k, 0) + 1; a.plot(k * .25, H[k], "o", color=PEN, ms=8.5, mec="white", mew=.8)
a.set_ylim(0, max(H.values()) + 1.5); a.set_yticks([]); a.set_xticks([-8, -6, -4, -2, 0], ["−8", "−6", "−4", "−2", "0"]); a.set_xlabel("exponente del eco (cada punto, un estallido)")
a = A[1]; cs = [2] * n[2] + [1] * n[1] + [0] * n[0]; a.set_xlim(-.7, 13.7); a.set_ylim(-4, 13.4); a.axis("off"); a.set_aspect("equal")
for i, k in enumerate(cs): a.add_patch(plt.Rectangle((i % 13 , 12.4 - i // 13), .84, .84, color=(MUTE, PEN, RED)[k], lw=0))
for i, (c, t) in enumerate(((RED, f"{n[2]} sin arreglo"), (PEN, f"{n[1]} con dos pulsos"), (MUTE, f"{n[0]} caben en −4"))): a.add_patch(plt.Rectangle((0, -2.1 - i * 1.05), .8, .8, color=c, lw=0)); a.text(1.2, -1.7 - i * 1.05, t, va="center")
for a, b in zip(A[2:], Q[0]["bandas"]): t = np.arange(len(b["y"])) * Q[0]["dt"]; a.plot(t, b["y"], color=PEN, lw=2.6); a.plot(t, b["m"], color=RED, lw=2.4, ls=(0, (5, 3))); a.set_yticks([]); a.text(t[-1], .8, f"{'aguda' if b['nu'] > 600 else 'grave'}, {b['nu']} MHz", ha="right", weight="bold"); a.set_ylim(-.12, 1.25)
A[2].set_xticks([]); A[3].set_xlabel("tiempo (ms). Azul: medido"); fig.savefig("ley2_grande.png", dpi=140, facecolor="white")

"""Dibuja que se puede saber de lo que dio el golpe (forma.png, forma_en.png) y guarda lo que usa la pagina (forma_resumen.json).
Escala del tercer cuadro: estrella de neutrones de 1.4 soles, radio 12.45 km (Miller y otros 2021, arXiv:2105.06979); agujero negro de 10 soles, 2GM/c^2 = 29.5 km de radio;
una de las enanas blancas mas chicas, radio de unos 2100 km (Caiazzo y otros 2021, arXiv:2107.08458)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from comparar_catalogo import leer_catalogo
from ley2_candidatos import preparar, ajustar
J = json.load(open("forma.json")); C = leer_catalogo(); ok = [r for r in J["saltos"] if r["minimo"] >= .5 and r["bandas"] >= 2]; fino = [r for r in ok if r["dt"] < 1]; KM = 2 * max(r["dt"] for r in fino) * 1e-3 * 299792.458
no = sum(r["p"] < .001 for r in J["copias"]); fab = [p for r in J["copias"] for p in r["fabricadas"]]; N = "FRB20190815B"; c = next(r for r in J["copias"] if r["nombre"] == N); d = preparar(N, float(C[N][0]["dm_fitb"])); d["curva"] = 1; q = ajustar(d, "doble"); B = []
for i in (6, 4, 2): g = max(d["Y"][i]); B.append(dict(nu=int(round(d["nu"][i])), y=[round(float(v / g), 3) for v in d["Y"][i][6:36]], m=[round(float(v / g), 3) for v in q["curva"][i][6:36]]))
y = np.array(B[1]["y"]); pk = [i for i in range(1, len(y) - 1) if y[i] > y[i - 1] and y[i] > y[i + 1] and y[i] > .5]; assert len(pk) == 2      # los dos picos, como se ven en la nota media
S = dict(copias=[no, len(J["copias"])], fabricadas=[sum(p < .001 for p in fab), len(fab)], saltos=len(fino), de=len(J["saltos"]), km=round(KM), nombre=N, separacion=round(c["separacion_ms"], 1), dt=d["dt"], picos=pk, bandas=B)
json.dump(S, open("forma_resumen.json", "w"), separators=(",", ":")); print({k: v for k, v in S.items() if k != "bandas"}, [b["nu"] for b in B])
INK, SOFT, PEN, RED, MUTE = "#141b3c", "#4d5273", "#1f3fc4", "#cf1f2e", "#b9b3bf"
plt.rcParams.update({"font.family": "Inter", "font.size": 13, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "axes.edgecolor": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "xtick.major.size": 0})
TX = dict(es=("¿Qué forma tiene lo que dio el golpe?", "La señal no la muestra. Sí le pone límites.",
    ("El eco habla de la nube", "Tres nubes distintas dan el mismo retraso:\nun solo eco no dice cuál es."), (f"En {no} de {len(J['copias'])}, el segundo golpe no es copia", "Un rebote sencillo guardaría la misma proporción\nen todas las notas. Aquí cambia."), (f"El motor mide unos {round(KM, -2):.0f} km o menos", f"En {len(fino)} estallidos la señal se enciende en menos de\n2 ms. En ese tiempo la luz recorre {KM:.0f} km."),
    "lo que dio\nel golpe", "aquí", "No está a escala", ("aguda", "media", "grave"), "tiempo (ms). Azul: medido", ("cabe aquí\nadentro", "estrella de neutrones: 25 km", "agujero negro de 10 soles: 59 km", "una de las\nenanas blancas\nmás chicas:\nunos 4200 km"), "A escala. Es el tamaño máximo, no la forma. Un pedazo chico de una estrella más grande también cabría.", "forma.png"),
  en=("What shape is the thing that flashed?", "The signal does not show it. It does set limits.",
    ("The echo speaks of the cloud", "Three different clouds give the same delay:\na single echo cannot tell which one it is."), (f"In {no} of {len(J['copias'])}, the second pulse is not a copy", "A simple reflection would keep the same ratio\nin every band. Here the ratio changes."), (f"The engine is about {round(KM, -2):.0f} km or smaller", f"In {len(fino)} bursts the signal switches on in under\n2 ms. In that time light travels {KM:.0f} km."),
    "the source", "here", "Not to scale", ("high", "middle", "low"), "time (ms). Blue: measured", ("it fits\nin here", "neutron star: 25 km", "10-solar-mass black hole: 59 km", "one of the\nsmallest white\ndwarfs: about\n4200 km"), "To scale. This is a maximum size, not a shape. A small patch of a larger star would also fit.", "forma_en.png"))
for tit, sub, h1, h2, h3, src, aqui, esc, nota, tie, obj, pie, sale in TX.values():
    fig = plt.figure(figsize=(16, 8.4)); fig.text(.02, .93, tit, fontsize=26, weight="bold"); fig.text(.02, .885, sub, fontsize=16, color=SOFT)
    for x, (h, s) in zip((.02, .345, .68), (h1, h2, h3)): fig.text(x, .795, h, fontsize=16.5, weight="bold"); fig.text(x, .705, s, fontsize=13, color=SOFT, linespacing=1.4)
    a = fig.add_axes([.02, .1, .29, .56]); a.axis("off"); a.set_aspect("equal"); a.set_xlim(-1.32, 1.32); a.set_ylim(-1.05, 1.05); f = .8; b = (1 - f * f) ** .5; u = np.linspace(0, 2 * np.pi, 300); a.plot(np.cos(u), b * np.sin(u), color=RED, lw=2.2, ls=(0, (5, 3)))
    a.plot([-f, f], [0, 0], color=MUTE, lw=2)
    for w in (2.55, 1.35, -1.0): x, y = np.cos(w), b * np.sin(w); a.plot([-f, x, f], [0, y, 0], color=PEN, lw=2); a.scatter([x + k for k in (-.05, .05, 0)], [y, y, y + .05], s=(330, 330, 380), color=MUTE, zorder=3, lw=0)
    a.scatter([-f], [0], s=520, color="white", edgecolor=INK, lw=2, zorder=4); a.text(-f, -.012, "?", ha="center", va="center", fontsize=17, weight="bold", zorder=5); a.scatter([f], [0], s=130, color=INK, zorder=4); a.text(1.06, 0, aqui, va="center", weight="bold"); a.annotate(src, (-f - .03, -.12), (-1.28, -.62), va="top", weight="bold", linespacing=1.2, arrowprops=dict(arrowstyle="-", color=INK, lw=1.2, relpos=(.4, 1))); a.text(1.32, -1.0, esc, color=SOFT, ha="right")
    for j, (z, nn) in enumerate(zip(B, nota)):
        a = fig.add_axes([.345, .48 - j * .19, .29, .165]); t = np.arange(len(z["y"])) * S["dt"]; a.plot(t, z["y"], color=PEN, lw=2.6, marker="o", ms=5); a.set_yticks([]); a.set_ylim(-.15, 1.2); a.set_xlim(0, 28); a.text(28, .72, f"{nn}, {z['nu']} MHz", ha="right", weight="bold"); [a.axvline(v * S["dt"], color=RED, lw=1.8, ls=(0, (3, 3)), zorder=0) for v in pk]
        a.set_xlabel(f"{N}   {tie}") if j == 2 else a.set_xticks([])
        if j == 0: a.text(pk[0] * S["dt"] - .4, 1.03, "1", color=RED, ha="right", weight="bold"); a.text(pk[1] * S["dt"] + .4, 1.03, "2", color=RED, weight="bold")
    a = fig.add_axes([.68, .1, .31, .56]); a.set_aspect("equal", adjustable="box"); a.set_xlim(0, 1050); a.set_ylim(0, 640); a.axis("off"); R = KM / 2; cx, cy = R + 5, 320
    a.add_patch(plt.Circle((680 + 2100, cy), 2100, color="#dcd8e2", lw=0))
    a.add_patch(plt.Circle((cx, cy), R, fill=False, ec=RED, lw=2.4, ls=(0, (5, 3)))); a.add_patch(plt.Circle((cx - 205, cy - 40), 12.45, color=PEN, lw=0)); a.add_patch(plt.Circle((cx - 205, cy - 140), 29.5, color=INK, lw=0))
    a.text(cx, cy + 130, obj[0], ha="center", va="center", fontsize=17, weight="bold", color=RED, linespacing=1.15); a.text(cx - 165, cy - 40, obj[1].replace(": ", ":\n"), linespacing=1.15, va="center", fontsize=11.5, weight="bold"); a.text(cx - 165, cy - 140, obj[2].replace(": ", ":\n"), va="center", fontsize=11, weight="bold", linespacing=1.15)
    a.text(720, 320, obj[3], fontsize=12, weight="bold", va="center", linespacing=1.3); a.text(cx, 2, f"{KM:.0f} km", ha="center", color=RED, weight="bold", va="top")
    fig.text(.68, .035, pie[:pie.index(".", 12) + 1] + "\n" + pie[pie.index(".", 12) + 2:], fontsize=11.5, color=SOFT, linespacing=1.4); fig.savefig(sale, dpi=140, facecolor="white"); plt.close(fig)

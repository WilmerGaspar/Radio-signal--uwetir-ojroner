"""Imagenes de la geometria: la recta del eco, la galeria de figuras y la recreacion del destello (dibujo fijo y animacion)."""
import io, json, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from PIL import Image
from leyes import *
from recta import pendiente
INK, SOFT, GRID, PEN, RED, MUTE = "#141b3c", "#4d5273", "#f3dcda", "#1f3fc4", "#cf1f2e", "#b9b3bf"
plt.rcParams.update({"font.family": "Inter", "font.size": 12, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": INK, "axes.spines.top": False, "axes.spines.right": False, "xtick.major.size": 0, "ytick.major.size": 0, "xtick.minor.size": 0, "ytick.minor.size": 0})
C = json.load(open("confirmacion.json"))["estallidos"]; T = [d for d in C if d["fuerza"] >= 15]; Q = json.load(open("recta.json")); U = {r["nombre"]: r for r in Q["estallidos"]}
NOM = "FRB20180817A"; d0 = next(d for d in T if d["nombre"] == NOM); e = d0["eco"]; z = np.load(f"curvas_bandas/{NOM}.npz"); x = z["x"]; pk = pico(x); dt = float(z["dt_ms"]); w = x / x[pk - 5:pk + 5].max(); B = z["bandas"].astype(float)

def recta():
    fig, A = plt.subplots(1, 3, figsize=(15, 6.7)); fig.subplots_adjust(left=.045, right=.985, top=.71, bottom=.11, wspace=.22)
    r = Q["resumen"]; fig.text(.02, .935, "El eco dibuja una línea recta", fontsize=25, weight="bold"); fig.text(.02, .885, "Y el ángulo de esa recta dice cuánto dura el eco, como un goniómetro", fontsize=14, color=SOFT)
    for a, h, q in zip(A, ("1. La figura de un estallido", "2. Cada frecuencia, su ángulo", "3. El ángulo contra la medida oficial"),
        (f"{NOM}. Al bajar, los puntos\nsiguen una recta que sale del origen", "El mismo estallido: mientras más grave,\nmás se acuesta contra la diagonal", f"{r['n']} estallidos nuevos, regla escrita antes.\nCoinciden en el orden: rho {r['rho']:.2f}")):
        X0 = a.get_position().x0; fig.text(X0, .815, h, fontsize=15.5, weight="bold"); fig.text(X0, .74, q, fontsize=12, color=SOFT, linespacing=1.4)
    a = A[0]; i = np.arange(pk - 14, pk + 1); j = np.arange(pk + 1, pk + 40); m = pendiente(x, pk); a.plot([0, 1.05], [0, 1.05], color=MUTE, lw=1.5, ls=(0, (5, 4))); k = np.arange(pk - 14, pk + 40)
    a.plot(w[k], w[k + LAG], color=PEN, lw=1.2, alpha=.35); a.plot(w[i], w[i + LAG], "o", color=MUTE, ms=7, mec="white"); a.plot(w[j], w[j + LAG], "o", color=PEN, ms=8, mec="white"); a.plot([0, 1.02], [0, 1.02 * m], color=RED, lw=3)
    a.set_xlim(-.12, 1.12); a.set_ylim(-.12, 1.12); a.set_xlabel("medida de ahora"); a.set_ylabel("2 puntos después"); a.text(.52, .93, "sube", color=SOFT, ha="center"); a.text(1.08, .44, f"pendiente {m:.2f}", weight="bold", ha="right"); a.text(1.0, 1.045, "diagonal", color=SOFT, ha="right")
    a = A[1]; cm = LinearSegmentedColormap.from_list("f", ["#cf1f2e", "#7a2f9a", "#1f3fc4"]); a.plot([0, 1.02], [0, 1.02], color=MUTE, lw=1.5, ls=(0, (5, 4))); a.text(.78, .845, "diagonal", rotation=45, color=SOFT, ha="center", va="center"); ang = []
    for nu, b in zip(NU, B):
        t = e["tau600"] * (nu / 600) ** -4.; s = b[pk - 15:pk + 40]; p = pk - 15 + pico(s); ang.append((nu, np.degrees(np.arctan(pendiente(b, p, int(np.clip(round(1.5 * t / dt), 4, 60)))))))
    for nu, g in ang: g_ = np.radians(g); a.plot([0, np.cos(g_)], [0, np.sin(g_)], color=cm((nu - 425) / 350), lw=3)
    ly = -9
    for nu, g in sorted(ang, key=lambda q: q[1]): ly = max(np.sin(np.radians(g)), ly + .062); a.plot([np.cos(np.radians(g)) + .01, 1.1], [np.sin(np.radians(g)), ly], color=GRID, lw=1); a.text(1.12, ly, f"{int(nu)} MHz", va="center", fontsize=11)
    a.set_xlim(-.03, 1.42); a.set_ylim(-.12, 1.28); a.set_xticks([]); a.set_yticks([]); a.spines[["left", "bottom"]].set_visible(False); a.plot([0], [0], "o", color=INK, ms=8)
    a = A[2]; P = np.array([[q["tau600"], q["tau_geo"]] for q in Q["estallidos"]]); a.loglog([.3, 130], [.3, 130], color=MUTE, lw=1.5, ls=(0, (5, 4))); a.loglog(*P.T, "o", color=PEN, ms=9, mec="white"); a.set_xticks([1, 10], ["1", "10"]); a.set_yticks([1, 10, 100], ["1", "10", "100"]); a.grid(color=GRID); a.set_axisbelow(True)
    a.set_xlim(.35, 140); a.set_ylim(.8, 140); a.set_xlabel("eco oficial a 600 MHz (ms)"); a.set_ylabel("eco medido con el ángulo (ms)"); a.text(3.4, 2.1, "iguales", color=SOFT, rotation=45); a.text(125, .95, "los ecos cortos salen de más:\nel pulso tiene su propio ancho", color=SOFT, va="bottom", ha="right", linespacing=1.3)
    fig.savefig("recta_del_eco.png", dpi=150, facecolor="white"); plt.close(fig); return ang

def galeria():
    BG = "#0f1330"; cm = LinearSegmentedColormap.from_list("g", ["#6f8bff", "#c98bff", "#ff8a8f", "#ffd9c9"]); nm = LogNorm(.4, 25); O = []
    for d in T:
        q = np.load(f"curvas_bandas/{d['nombre']}.npz"); y = q["x"]; p = pico(y); O.append((d["tau_oficial"] if d["tau_oficial"] > 0 else -1 / (1 + (y[p - 6:p + 7].sum() / y[p])), d, y[p - 12:p + 34] / y[p - 2:p + 3].max()))
    O.sort(key=lambda q: q[0]); fig = plt.figure(figsize=(14, 12.6), facecolor=BG); gs = fig.add_gridspec(7, 10, left=.03, right=.97, top=.865, bottom=.075, hspace=.12, wspace=.08)
    fig.text(.03, .945, "Setenta estallidos, setenta figuras", fontsize=27, weight="bold", color="white"); fig.text(.03, .908, "Cada figura es un estallido real de CHIME. Arriba, sin eco: escuadras y triángulos. Abajo, con eco largo: hojas pegadas a la diagonal", fontsize=13.5, color="#c4caf0")
    for (m, d, y), s in zip(O, gs):
        a = fig.add_subplot(s); t = d["tau_oficial"] * (400.2 / 600) ** 4 if d["tau_oficial"] > 0 else None; c = cm(nm(max(t, .4))) if t else "#8088b5"; a.plot([-.1, 1.1], [-.1, 1.1], color="#343b6e", lw=1)
        a.fill(y[:-2], y[2:], color=c, alpha=.2, lw=0); a.plot(y[:-2], y[2:], color=c, lw=1.7, solid_joinstyle="round"); a.set_xlim(-.3, 1.18); a.set_ylim(-.3, 1.18); a.set_aspect("equal"); a.axis("off")
    ca = fig.add_axes([.6, .042, .37, .014]); ca.imshow(np.linspace(0, 1, 300)[None], cmap=cm, aspect="auto", extent=(0, 1, 0, 1)); ca.set_yticks([]); ca.spines[:].set_visible(False)
    ca.set_xticks([float(nm(v)) for v in (.5, 1, 3, 10, 20)], ["0.5", "1", "3", "10", "20 ms"]); ca.tick_params(colors="#c4caf0"); fig.text(.585, .049, "Color: eco oficial a 600 MHz", ha="right", va="center", color="#c4caf0"); fig.text(.03, .049, "Gris: sin eco medido", va="center", color="#c4caf0")
    fig.savefig("galeria_figuras.png", dpi=130, facecolor=BG); plt.close(fig); return len(O)

# --- recreacion: nube delgada; la luz que llega desde el angulo a tarda a^2 (en unidades de tau600), y su brillo cae como e^(-a^2 / a0(nu)^2)
n = 420; yy, xx = np.mgrid[-1:1:n * 1j, -1:1:n * 1j]; RMAX = 2.75; r2 = (xx ** 2 + yy ** 2) * RMAX ** 2; COL = ((425, 0), (575, 1), (775, 2)); ANCHO = max(e["ancho"], dt / 2)
def cielo(t):
    I = np.zeros((n, n, 3))
    for nu, c in COL: tn = (nu / 600) ** -4.; I[..., c] = np.exp(-r2 / tn) * np.exp(-.5 * ((t - r2 * e["tau600"]) / (ANCHO + .9 + .06 * t)) ** 2)
    return np.clip(I ** .55 * 1.05, 0, 1)
def quieto(a, t): a.imshow(cielo(t), extent=(-1, 1, -1, 1), origin="lower"); a.set_xticks([]); a.set_yticks([]); a.spines[:].set_visible(False)
def recreacion():
    BG = "#05060f"; fig = plt.figure(figsize=(15, 8.2), facecolor=BG); fig.text(.03, .93, "Así se vería el destello con ojos de radio", fontsize=26, weight="bold", color="white")
    fig.text(.03, .888, f"Recreación calculada con el eco medido de {NOM}; no es una foto. Rojo: notas graves. Azul: notas agudas.", fontsize=14, color="#c4caf0"); TS = (0, 5, 15, 40); txt = ("llega la luz directa", "aparece un anillo", "el anillo crece y se apaga el azul", "solo quedan las notas graves")
    for k, (t, s) in enumerate(zip(TS, txt)): a = fig.add_axes([.03 + k * .2375, .37, .2275, .2275 * 15 / 8.2]); quieto(a, t); a.text(.04, .93, f"{t} ms", transform=a.transAxes, color="white", fontsize=16, weight="bold"); a.text(.04, .045, s, transform=a.transAxes, color="white", fontsize=12.5)
    a = fig.add_axes([.03, .085, .94, .23], facecolor=BG); i = np.arange(pk - 8, pk + 56); tt = (i - pk + 1) * dt; a.fill_between(tt, 0, np.maximum(w[i], 0), color="#6f8bff", alpha=.25, lw=0); a.plot(tt, w[i], color="#a9bbff", lw=2.2)
    for t in TS: a.axvline(t, color="#ff8a8f", lw=1.6, ls=(0, (4, 3)))
    a.set_xlim(tt[0], tt[-1]); a.set_ylim(-.12, 1.1); a.set_yticks([]); a.spines[["left"]].set_visible(False); a.spines["bottom"].set_color("#8088b5"); a.tick_params(colors="#c4caf0"); a.set_xlabel("tiempo (ms)", color="#c4caf0"); a.text(tt[-1], .85, "lo que midió CHIME", ha="right", color="white", fontsize=13, weight="bold")
    fig.savefig("recreacion_eco.png", dpi=130, facecolor=BG); plt.close(fig)
def animacion():
    BG = "#05060f"; F = []; i = np.arange(pk - 8, pk + 52); tt = (i - pk + 1) * dt
    for k in list(range(2, len(i))) + [len(i) - 1] * 12:
        fig = plt.figure(figsize=(10.8, 4.7), facecolor=BG); a = fig.add_axes([.015, .06, .36, .36 * 10.8 / 4.7]); quieto(a, tt[k]); a.text(0, 1.03, "Recreación en el cielo", transform=a.transAxes, color="white", fontsize=13, weight="bold")
        b = fig.add_axes([.41, .13, .29, .74], facecolor=BG); b.plot(tt, w[i], color="#2c3363", lw=1.5); b.plot(tt[:k + 1], w[i][:k + 1], color="#a9bbff", lw=2.4); b.plot(tt[k], w[i][k], "o", color="white", ms=8); b.set_title("Señal real", color="white", fontsize=13, weight="bold", loc="left"); b.set_xlabel("ms", color="#c4caf0")
        c = fig.add_axes([.73, .13, .255, .74], facecolor=BG); c.plot([0, 1], [0, 1], color="#343b6e", lw=1.2); c.plot(w[i][:k - 1], w[i][2:k + 1], color="#a9bbff", lw=1.8, marker="o", ms=3.5); c.plot(w[i][k - 2], w[i][k], "o", color="white", ms=8); c.set_title("Su figura", color="white", fontsize=13, weight="bold", loc="left"); c.set_xlim(-.15, 1.1); c.set_xticks([])
        if k > 28: c.plot([0, 1], [0, pendiente(x, pk)], color="#ff8a8f", lw=2.4)
        for q in (b, c): q.set_ylim(-.15, 1.1); q.set_yticks([]); q.spines[["left"]].set_visible(False); q.spines["bottom"].set_color("#8088b5"); q.tick_params(colors="#c4caf0")
        s = io.BytesIO(); fig.savefig(s, dpi=90, facecolor=BG); plt.close(fig); s.seek(0); F.append(Image.open(s).convert("RGB").quantize(128, dither=Image.Dither.NONE))
    F[0].save("animacion_eco.gif", save_all=True, append_images=F[1:], duration=110, loop=0)
if __name__ == "__main__": print([(int(a), round(b, 1)) for a, b in recta()]); print(galeria()); recreacion(); animacion()

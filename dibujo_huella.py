"""Figuras de la busqueda de materiales: espectro y mapa de la galaxia UGC 10667, y percolacion del estallido FRB20190425A."""
import json, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, espectro as E
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import Ellipse
from scipy.ndimage import label
INK, SOFT, PEN, RED, MUTE = "#141b3c", "#4d5273", "#1f3fc4", "#cf1f2e", "#b9b3bf"
plt.rcParams.update({"font.family": "Inter", "font.size": 12, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": INK, "axes.spines.top": False, "axes.spines.right": False, "xtick.major.size": 0, "ytick.major.size": 0})

def galaxia():
    S = np.array([m for m in map(E.medir, range(len(E.D["I"]))) if m]); S = S[np.argsort(S[:, 0])]; l, f = S[:, 0], S[:, 1]; z = 1 + E.Z
    fig = plt.figure(figsize=(15, 7.6)); a = fig.add_axes([.05, .1, .52, .69]); b = fig.add_axes([.625, .16, .355, .63])
    fig.text(.02, .935, "De qué está hecha la galaxia de donde parece venir el estallido", fontsize=24, weight="bold")
    fig.text(.02, .885, "UGC 10667, la candidata para FRB20190425A. Luz infrarroja del telescopio SPHEREx de la NASA", fontsize=14, color=SOFT)
    a.plot(l, f, "o", ms=6.5, color=MUTE, mec="white", mew=.6)
    for l0, w, col in ((3.32 * z, .17, RED), (4.0523 * z, .017, PEN)):
        k = np.abs(l - l0) < w; a.plot(l[k], f[k], "o", ms=9, color=col, mec="white", mew=1)
    k = ((l > 2.95) & (l < 3.2)) | ((l > 3.7) & (l < 4.0)); p = np.polyfit(l[k], f[k], 1); x = np.array([3.1, 3.8]); a.plot(x, np.polyval(p, x), color=INK, lw=1.4, ls=(0, (5, 4)))
    a.annotate("Carbono\nmoléculas tipo hollín", (3.45, 6.95), (3.5, 8.5), fontsize=14, weight="bold", color=RED, ha="center", arrowprops=dict(arrowstyle="-", color=RED, lw=1.5))
    a.annotate("Hidrógeno (indicio)", (4.185, 4.75), (4.42, 6.3), fontsize=14, weight="bold", color=PEN, ha="center", arrowprops=dict(arrowstyle="-", color=PEN, lw=1.5))
    a.annotate("Luz de estrellas viejas", (1.72, 10.75), (1.75, 11.5), fontsize=14, weight="bold", ha="center"); a.set_xlim(.7, 5.05); a.set_ylim(0, 12.2)
    a.set_xlabel("color infrarrojo (micras)"); a.text(0, 1.02, "brillo (milijansky)", transform=a.transAxes, color=SOFT)
    m = np.load("mapas_ugc10667.npz"); g = m["este"]; h = m["carbono"]; cm = LinearSegmentedColormap.from_list("c", ["#ffffff", "#f6c9c4", "#e0696b", "#cf1f2e", "#6d0f22"])
    b.imshow(np.sqrt(np.clip(h, 0, None)), origin="lower", extent=[g[0] - 3, g[-1] + 3] * 2, cmap=cm, vmin=.04, interpolation="nearest"); b.contour(g, g, m["continuo"], levels=[.03, .15, .6], colors=SOFT, linewidths=1.1)
    for n, ls in ((1, "-"), (2, (0, (5, 3)))): b.add_patch(Ellipse((34.9, -1), 22 * n, 24 * n, fill=False, ec=PEN, lw=2.4, ls=ls))
    b.set_xlim(62, -40); b.set_ylim(-38, 40); b.set_xticks([]); b.set_yticks([]); [s.set_visible(True) for s in b.spines.values()]
    b.text(0, 1.02, "Dónde está el carbono, y de dónde llegó el estallido", transform=b.transAxes, fontsize=14, weight="bold")
    b.text(35, 26, "de aquí llegó\nel estallido", color=PEN, weight="bold", ha="center", fontsize=13); b.text(-21, 17, "galaxia", color=INK, weight="bold", ha="center", fontsize=13)
    b.plot([-36, -36 + 31.8], [-33, -33], color=INK, lw=2.5); b.text(-20, -31, "65 000 años luz", ha="center"); b.text(0, -.045, "Azul: margen de 1 y de 2 sigmas de la posición de CHIME.\nGris: contornos de la luz de las estrellas.", transform=b.transAxes, va="top", color=SOFT, fontsize=11.5, linespacing=1.4)
    fig.savefig("huella_galaxia.png", dpi=170, facecolor="white"); plt.close(fig)

def hilo():
    G = np.load("golpe_FRB20190425A.npz"); B, P = G["B"], int(G["pico"]); M = B[~np.isnan(B[:, 0])][:, P - 40:P + 41]; R = json.load(open("percolacion.json"))["golpe"]; r = np.random.default_rng(3); V = r.permutation(M.ravel()).reshape(M.shape)
    fig, A = plt.subplots(1, 3, figsize=(15, 6.9)); fig.subplots_adjust(left=.05, right=.985, top=.69, bottom=.1, wspace=.13)
    fig.text(.02, .93, "Percolación: ¿cuándo se juntan las casillas en un solo camino?", fontsize=24, weight="bold"); fig.text(.02, .875, "Se prenden las casillas de la más brillante a la más débil, hasta que un camino cruza de abajo hasta arriba", fontsize=14, color=SOFT)
    from percolacion import cruza
    for a, Q, p, t, s in zip(A, (M, V, V), (R["cruza"], R["cruza"], cruza(V)), ("El estallido real", "Las mismas casillas, revueltas", "Revueltas y llenando más"), ("cruza con el {:.1f}% prendido", "con ese mismo {:.1f}% no cruza nada", "solo cruza al llegar al {:.0f}%")):
        on = Q >= np.sort(Q.ravel())[::-1][int(round(p * Q.size)) - 1]; L, _ = label(on); c = np.intersect1d(L[0][L[0] > 0], L[-1][L[-1] > 0]); im = on.astype(int); im[np.isin(L, c)] = 2
        a.imshow(im, origin="lower", aspect="auto", cmap=ListedColormap(["#ffffff", "#b9c3ee", RED]), vmin=0, vmax=2, interpolation="nearest", extent=[-40 * .983, 41 * .983, 400, 800]); a.set_xlabel("milésimas de segundo"); [q.set_visible(True) for q in a.spines.values()]
        x0 = a.get_position().x0; fig.text(x0, .775, t, fontsize=16, weight="bold"); fig.text(x0, .725, s.format(100 * p), fontsize=13, color=SOFT)
        if a is not A[0]: a.set_yticks([])
    A[0].set_ylabel("frecuencia (MHz)"); A[0].text(5, 755, "rojo: el camino\nque cruza", color=RED, weight="bold"); fig.savefig("percolacion_golpe.png", dpi=170, facecolor="white"); plt.close(fig)

def atomos():
    d = np.load("atomos_ugc10667.npz"); R = json.load(open("atomos.json"))["islas"]; cm = LinearSegmentedColormap.from_list("a", ["#eef0fb", "#b9c3ee", "#6f84dd", PEN, "#0f1f6b"]); X, Y, ok = d["E"], d["N"], d["campo"]
    fig, A = plt.subplots(2, 3, figsize=(15, 9.3)); fig.subplots_adjust(left=.02, right=.98, top=.8, bottom=.065, wspace=.05, hspace=.3)
    fig.text(.02, .945, "Los átomos de la galaxia, uno por uno", fontsize=25, weight="bold"); fig.text(.02, .905, "Es la misma galaxia seis veces, cada una con la luz de un solo átomo. Carbono: SPHEREx (NASA). Los demás: SDSS-MaNGA", fontsize=14, color=SOFT)
    mc = np.load("mapas_ugc10667.npz"); pc = json.load(open("percolacion.json"))["mapas"]["carbono"]["2.0"]
    for a, n in zip(A.flat, ("Hidrógeno", "Oxígeno", "Nitrógeno", "Azufre", "Carbono", "Neón")):
        if n == "Carbono": X, Y = np.meshgrid(mc["este"], mc["norte"]); ok = np.ones(X.shape, bool); v, q, u, t1, t0 = mc["carbono"], mc["carbono_s"], 2, pc["isla"], pc["control_max"]
        else: X, Y, ok = d["E"], d["N"], d["campo"]; l = R[n]["linea"]; v, q, u, t1, t0 = d[l], d[l + "_q"], 3, R[n]["isla"], R[n]["ruido"]
        v = np.where(ok & (np.nan_to_num(q, nan=-9) > 2) & np.isfinite(v), v, 0); t = np.percentile(v[ok], 99.5); im = np.ma.masked_where(~ok, np.sqrt(np.clip(v / t, 0, 1)))
        a.pcolormesh(X, Y, im, cmap=cm, vmin=0, vmax=1, shading="nearest", rasterized=True); L, _ = label(np.nan_to_num(q, nan=-9) > u); k = np.bincount(L.ravel()); k[0] = 0; a.contour(X, Y, (L == k.argmax()).astype(float), levels=[.5], colors=RED, linewidths=1.6)
        for m, ls in ((1, "-"), (2, (0, (5, 3)))): a.add_patch(Ellipse((34.9, -1), 22 * m, 24 * m, fill=False, ec=INK, lw=1.6, ls=ls))
        a.set_xlim(60, -20); a.set_ylim(-26, 25); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([]); [q_.set_visible(False) for q_ in a.spines.values()]; a.text(35, -1, "estallido", ha="center", va="center", color=INK)
        a.set_title(n, loc="left", fontsize=17, weight="bold", pad=22); a.text(0, 1.03, f"isla de {t1} casillas; la del ruido, {t0}" + (". Es un indicio" if n == "Neón" else ""), transform=a.transAxes, color=SOFT, fontsize=12.5)
    fig.text(.02, .02, "Rojo: la isla que encontró la percolación. Círculos: margen de 1 y de 2 sigmas de donde llegó el estallido. MaNGA no alcanzó a medir ahí; SPHEREx sí, y en el círculo entero no ve carbono.", color=SOFT, fontsize=12.5)
    fig.savefig("atomos_galaxia.png", dpi=170, facecolor="white"); plt.close(fig)

if __name__ == "__main__": galaxia(); hilo(); atomos()

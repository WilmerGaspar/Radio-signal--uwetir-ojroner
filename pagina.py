"""Arma la pagina (pagina.html) y los dibujos (tres_leyes.png, three_laws.png) desde confirmacion.json."""
import base64, html, json, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from leyes import *
from confirmar import brillo
from recta import pendiente
C = json.load(open("confirmacion.json")); R = C["resumen"]; T = [d for d in C["estallidos"] if d["fuerza"] >= 15]; E = sorted([d for d in T if d.get("eco")], key=lambda d: d["eco"]["alfa"])
p = max([d for d in E if d["eco"]["bandas"] == 8], key=lambda d: d["eco"]["tau600"])          # el de eco mas largo visto en las 8 bandas
z = np.load(f"curvas_bandas/{p['nombre']}.npz"); x = z["x"]; pk = pico(x); dt = float(z["dt_ms"]); B = z["bandas"].astype(float); e = p["eco"]
def curva(b, nu, a0=-12, a1=60):
    t = np.arange(pk + a0, pk + a1) * dt; y = b[pk + a0:pk + a1]; tau = e["tau600"] * (nu / 600) ** e["alfa"]; best = None
    for q in np.arange(-15, 10, .1):
        m = eco_medido(t, dt, pk * dt + q, e["ancho"], tau); A = (m * y).sum() / (m ** 2).sum(); c = ((A * m - y) ** 2).sum()
        if best is None or c < best[0]: best = (c, A * m)
    return y, best[1]
BA = [(nu, *curva(b, nu)) for nu, b in zip(NU, B)]
br, F = brillo(leer_catalogo()); idx = np.unique(np.geomspace(1, len(F), 110).astype(int)); logn = [[round(float(F[-i]), 2), int(i)] for i in idx]
v = lambda k: round(100 * R[k]["positivos"] / R[k]["n"]); P = R["pushchino"]; h3 = R["H3 todos"]; f1 = lambda q: f"{q:.1f}".replace("-", "−"); f2 = lambda q: f"{q:.2f}".replace("-", "−")
D = dict(nombre=p["nombre"], dt=dt, flecha=round(p["flecha"], 2), x=[round(float(q), 2) for q in x[pk - 18:pk + 43]], tau600=round(e["tau600"], 2),
    barras=[dict(es="Estallidos nuevos", en="New bursts", v=v("flecha"), c="--pen"), dict(es="Los mismos, al revés", en="The same, backwards", v=v("invertida"), c="--red"), dict(es="Solo ruido", en="Noise only", v=v("ruido"), c="--mute"), dict(es="Pulsos parejos inventados", en="Made-up even pulses", v=v("simetrico"), c="--mute")],
    h2=[[round(d["tau_oficial"], 2) if d["tau_oficial"] == d["tau_oficial"] else 0, round(d["flecha"], 2), d["nombre"]] for d in T],
    B=[dict(nu=int(n), d=[round(float(q), 2) for q in y], m=[round(float(q), 2) for q in m]) for n, y, m in BA],
    alfas=[dict(n=d["nombre"], a=round(d["eco"]["alfa"], 2), e=round(d["eco"]["err"], 2)) for d in E], push=round(P["frb20190203_600"], 4), logn=logn, corte=10, nA=int((F >= 10).sum()))
RV = json.load(open("revision.json")); V2 = RV["ley2"]; RA = next(q for q in V2["estallidos"] if q["nombre"] == "FRB20190228A"); mm = lambda q: f"{q[0]:.2f} ± {q[1]:.2f}".replace("-", "−")
Q = json.load(open("recta.json")); SP = json.load(open("segundo_pulso.json")); G = []
for d in T:
    y = np.load(f"curvas_bandas/{d['nombre']}.npz")["x"]; q = pico(y); t = d["tau_oficial"]; con_eco = t > 0
    G.append((t if con_eco else -1 / (1 + y[q - 6:q + 7].sum() / y[q]), dict(n=d["nombre"], t=round(t * (400.2 / 600) ** 4, 2) if con_eco else 0, y=[round(float(u), 2) for u in y[q - 12:q + 34] / y[q - 2:q + 3].max()])))
D.update(ancho=round(max(e["ancho"], dt / 2), 2), pend=round(float(pendiente(x, pk)), 3), recta=[[round(q["tau600"], 2), round(q["tau_geo"], 2), q["nombre"]] for q in Q["estallidos"]], gal=[v for _, v in sorted(G, key=lambda q: q[0])], hid={k: SP[k] for k in ("nombre", "dt_ms", "curva", "otros")})
b64 = lambda a: base64.b64encode(a.tobytes()).decode(); AT = json.load(open("atomos.json"))["islas"]; PE = json.load(open("percolacion.json")); MA = np.load("atomos_ugc10667.npz"); MC = np.load("mapas_ugc10667.npz")
def mapa(v, q, ok, E, N, paso):
    """Mapa a 8 bits: 0 fuera del campo, 1 sin luz clara, hasta 255. Columnas de este a oeste y filas de norte a sur."""
    v = np.where(ok & (np.nan_to_num(q, nan=-9) > 2) & np.isfinite(v), v, 0); u = np.where(ok, 1 + np.round(254 * np.sqrt(np.clip(v / np.percentile(v[ok], 99.5), 0, 1))), 0).astype("u1")
    if E[0, 0] < E[0, -1]: u, E, N = u[:, ::-1], E[:, ::-1], N[:, ::-1]
    if N[0, 0] < N[-1, 0]: u, E, N = u[::-1], E[::-1], N[::-1]
    f, c = np.where((N[:, 0] < 27) & (N[:, 0] > -28))[0], np.where((E[0] < 63) & (E[0] > -23))[0]; u = u[f[0]:f[-1] + 1, c[0]:c[-1] + 1]
    return dict(v=b64(np.ascontiguousarray(u)), nx=u.shape[1], ny=u.shape[0], d=paso, e0=round(float(E[0, c[0]]) + paso / 2, 2), n0=round(float(N[f[0], 0]) + paso / 2, 2))
XC, YC = np.meshgrid(MC["este"], MC["norte"]); pc = PE["mapas"]["carbono"]["2.0"]; D["atomos"] = []
for es, en in (("Hidrógeno", "Hydrogen"), ("Oxígeno", "Oxygen"), ("Nitrógeno", "Nitrogen"), ("Azufre", "Sulphur"), ("Carbono", "Carbon"), ("Neón", "Neon")):
    if es == "Carbono": m = mapa(MC["carbono"], MC["carbono_s"], np.ones(XC.shape, bool), XC, YC, 6.); isl = (pc["isla"], pc["control_max"])
    else: l = AT[es]["linea"]; m = mapa(MA[l], MA[l + "_q"], MA["campo"], MA["E"], MA["N"], .5); isl = (AT[es]["isla"], AT[es]["ruido"])
    D["atomos"].append(dict(es=es, en=en, isla=isl[0], ruido=isl[1], **m))
GO = np.load("golpe_FRB20190425A.npz"); gm = GO["B"]; gm = gm[~np.isnan(gm[:, 0])][:, int(GO["pico"]) - 40:int(GO["pico"]) + 41]; rk = np.empty(gm.size, "<u2"); rk[np.argsort(-gm.ravel(), kind="stable")] = np.arange(gm.size); D["perco"] = dict(r=b64(rk), nx=gm.shape[1], ny=gm.shape[0]); pg = PE["golpe"]
GR = json.load(open("ley2_resumen.json")); LG = json.load(open("ley2_juntas.json")); D["gr"] = {k: GR[k] for k in ("puntos", "zona", "candidatos")}
FO = json.load(open("forma_resumen.json")); D["fo"] = FO
sp = lambda es, en: f'<span data-en="{html.escape(en)}">{es}</span>'
paper = '<a href="https://arxiv.org/abs/2410.13561">arXiv:2410.13561</a>'
rho, ph = R["H2"]["rho"], R["H2"]["p"]; con, sin = R["con eco oficial"], R["sin eco oficial"]; raro = max(E, key=lambda d: abs(d["eco"]["alfa"] + 4) / d["eco"]["err"])
rep = {
 "n": str(R["usados"]),
 "h2es": sp(f"La relación es modesta pero clara (rho {rho:.2f}, p {ph:.3f}): parte de la flecha es el eco. Entre los que no tienen eco medido, {sin[0]} de {sin[1]} también van al lado positivo, pero son pocos para asegurarlo.",
            f"The link is modest but clear (rho {rho:.2f}, p {ph:.3f}): part of the arrow is the echo. Among bursts with no measured echo, {sin[0]} of {sin[1]} also lean positive, too few to be sure."),
 "h3es": sp(f"La teoría del plasma dice −4. Medimos {h3['n']} estallidos y el del medio da <b>{f1(h3['mediana'])}</b> (el rango confiable va de {f1(h3['ic95'][0])} a {f1(h3['ic95'][1])}). O sea: a la mitad de la frecuencia, el eco dura 16 veces más. Con las notas revueltas da {f1(abs(R['H3 frecuencias revueltas']))}, como debe ser.",
            f"Plasma theory says −4. The {h3['n']} bursts we could measure give a median of <b>{f1(h3['mediana'])}</b> (95% range: {f1(h3['ic95'][0])} to {f1(h3['ic95'][1])}). In other words, at half the frequency the echo lasts 16 times longer. With the frequencies scrambled it gives {f1(abs(R['H3 frecuencias revueltas']))}, as it should."),
 "pushes": sp(f"El grupo de Pushchino midió 211 ms en FRB 20190203 en una banda centrada en 110.25 MHz ({paper}). Llevado a 600 MHz con la ley de −4 serían {P['frb20190203_600']:.2f} ms, menos que el {P['fraccion_mas_eco']*100:.0f}% de los {P['n']} estallidos de CHIME con eco medido. El eco típico de CHIME duraría unos {P['mediana110_s']:.0f} segundos en Pushchino.",
              f"The Pushchino group measured 211 ms for FRB 20190203 in a band centred on 110.25 MHz ({paper}). Carried to 600 MHz with the −4 law that is {P['frb20190203_600']:.2f} ms, shorter than {P['fraccion_mas_eco']*100:.0f}% of the {P['n']} CHIME bursts with a measured echo. The typical CHIME echo would last about {P['mediana110_s']:.0f} seconds at Pushchino."),
 "b": f2(br[10]["exponente"]),
 "h4es": sp(f"es lo que sale (± {br[10]['err']:.2f}) con los {br[10]['n']} estallidos más brillantes de la tabla oficial. Los débiles se quedan cortos porque al telescopio se le escapan.", f"is what we get (± {br[10]['err']:.2f}) from the {br[10]['n']} brightest bursts in the official table. The faint ones fall short because the telescope misses many of them."),
 "rectaes": sp(f"Escribimos la regla antes de probarla en {Q['resumen']['n']} estallidos. El ángulo los ordena casi igual que la medida oficial: <b>{Q['resumen']['rho']:.2f}</b>, donde 1 es perfecto. Los ecos cortos salen más largos de lo que son, porque el pulso tiene su propio ancho.",
               f"We wrote the rule before testing it on {Q['resumen']['n']} bursts. The angle ranks them almost exactly as the official measurement does: <b>{Q['resumen']['rho']:.2f}</b>, where 1 is perfect. Short echoes come out too long, because the pulse has its own width."),
 "patron": sp(f"Lo revisamos con un segundo método, hecho aparte: {f1(V2['mediana'])} (de {f1(V2['ic95'][0])} a {f1(V2['ic95'][1])}). Y medimos una pieza patrón, FRB 20210415C, que <a href=\"https://arxiv.org/abs/2610.34848\">otro grupo ya publicó</a>: ellos dan {mm(RV['patron']['publicado'][0])} y {mm(RV['patron']['publicado'][1])}; nosotros, {mm(RV['patron']['leyes'])} y {mm(RV['patron']['revision'])}.",
               f"We checked it with a second, separately written method: {f1(V2['mediana'])} (from {f1(V2['ic95'][0])} to {f1(V2['ic95'][1])}). We also measured a reference burst, FRB 20210415C, that <a href=\"https://arxiv.org/abs/2610.34848\">another group has published</a>: they give {mm(RV['patron']['publicado'][0])} and {mm(RV['patron']['publicado'][1])}; we get {mm(RV['patron']['leyes'])} and {mm(RV['patron']['revision'])}."),
 "f_copia": sp(f"En {FO['copias'][0]} de {FO['copias'][1]}, el segundo golpe no es copia", f"In {FO['copias'][0]} of {FO['copias'][1]}, the second pulse is not a copy"),
 "f_km": sp(f"El motor mide unos {round(FO['km'], -2)} km o menos", f"The engine is about {round(FO['km'], -2)} km or smaller"),
 "f_kmp": sp(f"En {FO['saltos']} de {FO['de']} estallidos la señal se enciende en menos de 2 milésimas de segundo. En ese tiempo la luz recorre {FO['km']} km. Un objeto más grande tardaría más en encenderse entero.", f"In {FO['saltos']} of {FO['de']} bursts the signal switches on in under 2 thousandths of a second. Light travels {FO['km']} km in that time. A larger object would take longer to switch on as a whole."),
 "g_n": str(len(GR["puntos"])), "g_si": str(GR["cuenta"][0]), "g_mal": str(sum(GR["cuenta"][1:])), "g_dos": str(GR["cuenta"][1]), "g_duda": str(GR["cuenta"][2]), "g_no": str(GR["cuenta"][3]),
 "g_intro": sp(f"CHIME pone el −4 fijo en sus tablas. Aquí lo medimos libre, uno por uno. De {LG['juntas']['lista']} estallidos con eco, {len(GR['puntos'])} se dejaron medir bien. El del medio da <b>{f1(GR['mediana'])}</b> (el rango confiable va de {f1(GR['ic95'][0])} a {f1(GR['ic95'][1])}). Es un poco menos que el −4 de la teoría, justo en el borde de lo que se puede afirmar. La mayoría sigue la ley, pero con más desorden del que explica el ruido.",
               f"CHIME sets the −4 as fixed in its tables. Here we measured it freely, burst by burst. Out of {LG['juntas']['lista']} bursts with an echo, {len(GR['puntos'])} could be measured well. The median is <b>{f1(GR['mediana'])}</b> (95% range: {f1(GR['ic95'][0])} to {f1(GR['ic95'][1])}). That is slightly shallower than the −4 of theory, right at the edge of what can be claimed. Most bursts follow the law, but with more scatter than noise can explain."),
 "pulsoes": sp(f"La figura de {SP['nombre']} mostró un segundo pulso, unas tres milésimas y media después del primero y con el {SP['altura']*100:.0f}% de su altura. Creímos que era nuevo. Al revisar vimos que <a href=\"https://arxiv.org/abs/2106.04352\">CHIME ya lo había reportado en 2021</a>.",
               f"The figure of {SP['nombre']} showed a second pulse, about three and a half thousandths of a second after the first and {SP['altura']*100:.0f}% as high. We thought it was new. On checking, we saw that <a href=\"https://arxiv.org/abs/2106.04352\">CHIME had already reported it in 2021</a>."),
 "pulsonota": sp(f"El hallazgo es de CHIME. A nosotros nos sirve de prueba: mirando la figura se llega a lo mismo. Un detalle útil: su tabla nueva, el Catálogo 2, lo trae como un solo pulso, y la curva que ajustaron ahí se salta el segundo por {RV['dos_pulsos']['sin_explicar_cat2']:.0f} veces el ruido.",
                 f"The finding is CHIME's. For us it is a test passed: looking at the figure leads to the same place. One useful detail: their new table, Catalog 2, lists a single pulse, and the curve fitted there misses the second one by {RV['dos_pulsos']['sin_explicar_cat2']:.0f} times the noise."),
 "percoes": sp(f"El estallido FRB20190425A cruza con el {100*pg['cruza']:.1f}%. Revuelto hace falta cerca del {100*pg['revuelto']:.0f}%, y la teoría para puro ruido en un cuadro muy grande da {100*pg['regla_teorica']:.1f}%. El cuadro ya viene enderezado: CHIME corrigió el atraso de las notas graves.",
                f"The burst FRB20190425A crosses at {100*pg['cruza']:.1f}%. Shuffled, it takes about {100*pg['revuelto']:.0f}%, and the theory for pure noise on a very large grid gives {100*pg['regla_teorica']:.1f}%. The picture is already straightened: CHIME corrected the delay of the low notes."),
 "lean": "".join(f"<li data-en=\"{html.escape(b)}\">{a}</li>" for a, b in [
  ("Al pasar el tiempo al revés, la flecha cambia de signo exactamente.", "Running time backwards flips the sign of the arrow exactly."),
  ("La flecha, antes de normalizar, es 3 veces la función de asimetría de los púlsares, más los bordes de la ventana.", "Before normalising, the arrow is 3 times the pulsar skewness function, plus the edges of the window."),
  ("Si las fuentes llenan el espacio parejo, la cuenta cae con el brillo a la −1.5.", "If the sources fill space evenly, the count falls as brightness to the −1.5."),
  ("Un eco puro cae en una recta que pasa por el origen.", "A pure echo falls on a straight line through the origin."),
  (f"Contando con números exactos, {R['flecha']['positivos']} de los {R['usados']} estallidos tienen flecha positiva.", f"Counting with exact numbers, {R['flecha']['positivos']} of the {R['usados']} bursts have a positive arrow."),
  ("Lean certifica el plano, no la pieza: que los estallidos cumplan las leyes lo dicen las mediciones.", "Lean certifies the drawing, not the part: whether real bursts obey the laws is up to the measurements.")]),
 "limites": "".join(f"<li data-en=\"{html.escape(b)}\">{a}</li>" for a, b in [
  ("Las leyes ya se conocían. El eco de −4 es teoría de plasmas y el −1.5 es geometría del espacio. Nuestra flecha en la figura de Takens es, por álgebra, casi la misma función de asimetría que Stinebring y Cordes usaron en púlsares en 1981.", "The laws were already known. The −4 echo is plasma theory and −1.5 is the geometry of space. Our arrow in the Takens figure is, by algebra, almost the same skewness function that Stinebring and Cordes used on pulsars in 1981."),
  ("Lo nuestro es el camino: llegar a ellas desde la geometría, con las leyes 1 y 2 escritas antes de bajar los datos. En una búsqueda corta no encontramos a nadie que usara estas figuras con estos estallidos. Con otros métodos sí: Jiang y otros midieron en 2025 la subida y la bajada de 536 estallidos de CHIME.", "Our part is the route: reaching them from geometry, with laws 1 and 2 written down before downloading the data. In a short search we found nobody who had used these figures on these bursts. With other methods, yes: Jiang and others measured the rise and decay of 536 CHIME bursts in 2025."),
  ("Lo que le puede servir a otros: CHIME pone el −4 fijo en sus tablas, no lo mide. Aquí se midió libre en 281 estallidos, y en una búsqueda corta no encontramos otra medida así con tantos. Todavía no la ha revisado nadie de fuera.", "What may be useful to others: CHIME sets the −4 as fixed in its tables rather than measuring it. Here it was measured freely in 281 bursts, and in a short search we found no other such measurement with as many. Nobody outside has checked it yet."),
  ("CHIME escogió cuáles estallidos tienen eco suponiendo el −4, así que nuestra muestra puede estar cargada hacia ese valor.", "CHIME decided which bursts have an echo by assuming −4, so our sample may lean towards that value."),
  (f"En la primera tanda, la ley 2 solo se pudo medir en {h3['n']} de 29 estallidos con eco; los demás son débiles en varias notas. {raro['nombre']} se sale: da {f1(raro['eco']['alfa'])} ± {raro['eco']['err']:.1f}, pero con el segundo método da {f1(RA['alfa'])} ± {RA['err']:.1f} y con un tercero −2.0 ± 0.3. Sigue como candidato.", f"In the first batch, law 2 could be measured in only {h3['n']} of 29 bursts with an echo; the rest are faint in several bands. {raro['nombre']} stands out: it gives {f1(raro['eco']['alfa'])} ± {raro['eco']['err']:.1f}, but the second method gives {f1(RA['alfa'])} ± {RA['err']:.1f} and a third gives −2.0 ± 0.3. It remains a candidate."),
  (f"La ley 3 no estaba escrita de antemano y el corte de brillo (10) se escogió viendo los datos; con corte 5 sale {f2(br[5]['exponente'])}. Los brillos de CHIME son mínimos, no valores exactos.", f"Law 3 was not written down beforehand and the brightness cut (10) was chosen after seeing the data; a cut of 5 gives {f2(br[5]['exponente'])}. CHIME brightnesses are lower limits, not exact values."),
  ("Qué cosa produce el destello sigue sin saberse aquí. El eco habla del camino, no de la fuente.", "What makes the flash is still unknown here. The echo speaks of the road, not of the source.")])}
s = open("plantilla.html").read()
for k, q in rep.items(): s = s.replace("{{" + k + "}}", q)
assert "{{" not in s; s = s.replace("/*DATA*/null", json.dumps(D, separators=(",", ":"))); open("pagina.html", "w").write(s)

INK, SOFT, GRID, PEN, RED, MUTE = "#141b3c", "#4d5273", "#f3dcda", "#1f3fc4", "#cf1f2e", "#b9b3bf"
plt.rcParams.update({"font.family": "Inter", "font.size": 12, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "xtick.major.size": 0, "ytick.major.size": 0, "ytick.minor.size": 0, "xtick.minor.size": 0})
def dibujo(es, out):
    t = lambda a, b: a if es else b; fig, A = plt.subplots(1, 3, figsize=(15, 6.6)); fig.subplots_adjust(left=.035, right=.985, top=.7, bottom=.12, wspace=.2)
    fig.text(.02, .935, t("Los estallidos de radio llegan con eco", "Radio bursts arrive with an echo"), fontsize=25, weight="bold"); fig.text(.02, .885, t("Tres leyes sacadas de datos públicos del telescopio CHIME", "Three laws drawn from public CHIME telescope data"), fontsize=14, color=SOFT)
    for a, h, q in zip(A, (t("1. Suben de golpe y bajan despacio", "1. They rise at once and fall slowly"), t("2. Mientras más grave, más eco", "2. Lower frequency, longer echo"), t("3. Vienen de todas partes", "3. They come from everywhere")),
        (t(f"{R['flecha']['positivos']} de {R['usados']} estallidos nuevos lo cumplen.\nEjemplo: {p['nombre']}, real y al revés", f"True for {R['flecha']['positivos']} of {R['usados']} new bursts.\nExample: {p['nombre']}, real and reversed"),
         t(f"Exponente medido {f1(h3['mediana'])} ({f1(h3['ic95'][0])} a {f1(h3['ic95'][1])}), teoría −4.\nEl mismo estallido en ocho frecuencias", f"Measured exponent {f1(h3['mediana'])} ({f1(h3['ic95'][0])} to {f1(h3['ic95'][1])}), theory −4.\nThe same burst at eight frequencies"),
         t(f"Exponente medido {f2(br[10]['exponente'])} ± {br[10]['err']:.2f}, teoría −1.5.\n{br[10]['n']} estallidos con brillo de 10 o más", f"Measured exponent {f2(br[10]['exponente'])} ± {br[10]['err']:.2f}, theory −1.5.\n{br[10]['n']} bursts with fluence of 10 or more"))):
        a.text(0, 1.175, h, transform=a.transAxes, fontsize=15.5, weight="bold"); a.text(0, 1.045, q, transform=a.transAxes, fontsize=12, color=SOFT, linespacing=1.4)
    X = np.array(D["x"]); tt = np.arange(len(X)) * dt; a = A[0]; a.plot(tt, X + 34, color=PEN, lw=2.4); a.plot(tt, X[::-1], color=RED, lw=2.4); a.set_yticks([]); a.set_xlabel(t("tiempo (ms)", "time (ms)")); a.text(33, 34 + 17, t("real", "real"), weight="bold"); a.text(24, 17, t("al revés", "reversed"), weight="bold", ha="right")
    a = A[1]
    for k, (n, y, m) in enumerate(BA): g = m.max(); u = np.arange(len(y)) * dt; a.plot(u, y / g * .85 + k, color=PEN, lw=1.5); a.plot(u, m / g * .85 + k, color=RED, lw=2.2); a.text(u[-1], k + .22, f"{int(n)} MHz", ha="right", fontsize=11, bbox=dict(fc="white", ec="none", pad=1, alpha=.85))
    a.set_yticks([]); a.set_xlabel(t("tiempo (ms)   azul: medido   rojo: pulso con eco", "time (ms)   blue: measured   red: pulse with an echo"))
    a = A[2]; L = np.array(logn); m = L[:, 0] >= 10; a.loglog(*L[~m].T, "o", color=MUTE, ms=5); a.loglog(*L[m].T, "o", color=PEN, ms=6); q = np.array([5, 130]); a.loglog(q, D["nA"] * (q / 10) ** -1.5, color=RED, lw=2.4); a.set_xlim(.8, L[0, 0] * 1.4); a.set_ylim(.7, 5000); a.grid(color=GRID); a.set_axisbelow(True)
    a.set_xticks([1, 10, 100], ["1", "10", "100"]); a.set_yticks([1, 10, 100, 1000], ["1", "10", "100", "1000"]); a.set_xlabel(t("brillo (fluencia, Jy ms); gris: incompletos", "fluence (Jy ms); grey: incomplete")); a.text(1, 1.6, t("cuántos hay más brillantes", "number of brighter bursts"), color=SOFT); a.text(24, 260, t("teoría: −1.5", "theory: −1.5"), weight="bold")
    fig.savefig(out, dpi=150, facecolor="white"); plt.close(fig)
dibujo(True, "tres_leyes.png"); dibujo(False, "three_laws.png"); print(p["nombre"], D["flecha"], raro["nombre"], len(s))

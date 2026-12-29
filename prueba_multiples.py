"""El agente, congelado, cuenta pulsos en los estallidos con varios subpulsos del Catalogo 1.
Reglas escritas ANTES de bajar los datos:
- "esperado" = subpulsos del catalogo, juntando los que estan a menos de 8 ms (el motor no los separa:
  distancia minima 8 puntos, y cada punto dura 0.983 ms).
- "varios" = el agente cuenta 2 o mas. Se compara con los estallidos de un solo pulso de curvas/.
- resultado principal: solo donde el agente dice que su conteo es seguro (fuerza >= 15 en intensidad, 22 en onda).
Cambios DESPUES de ver el dibujo (el agente no se toco):
- en 2 de los 41 archivos cada punto dura 1.97 ms, no 0.983: ahora la regla es 8 PUNTOS de cada archivo.
  Con la regla original: ve varios en 10/12, conteo exacto 5/12.
- se agrega "en su sitio": ademas del numero, cada pico debe caer a 3 puntos o menos de un subpulso oficial.
  Hacia falta: en FRB20181119D el numero coincidia con el catalogo por casualidad."""
import glob, json, os, numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from multiprocessing import Pool
from agente_raw import AgenteRaw, CONTEO_MIN
from comparar_catalogo import subpulsos
SEP, TOL = 8, 3      # en puntos

def esperado(t):
    """t en puntos"""
    k, ult = 1, t[0]
    for x in t[1:]:
        if x - ult >= SEP: k += 1; ult = x
    return k

def en_su_sitio(x, t):
    """Alinea los subpulsos oficiales con la curva (un solo corrimiento) y ve si cada pico cae en uno."""
    e = np.maximum(gaussian_filter1d(x - np.median(x), 2), 0); p, _ = find_peaks(e / e.max(), height=.30, distance=8); t = np.asarray(t)
    D = [np.abs(p[:, None] - (o + t)[None]).min(1).max() for o in np.arange(p.min() - t[-1] - TOL, p.max() + TOL, .25)]
    return bool(min(D) <= TOL)

def job(f):
    x = np.load(f)["x"]; r = AgenteRaw().correr(x); m = r["medida"]
    return dict(nombre=os.path.basename(f)[:-4], veredicto=r["veredicto"], montaje=m["montaje"], agente=m["picos_morse"], fuerza=round(m["fuerza"], 1), puntos=len(x), dt_ms=round(float(np.load(f)["dt_ms"]), 3), seguro=bool(m["fuerza"] >= CONTEO_MIN[m["montaje"]]))

if __name__ == "__main__":
    S = subpulsos(); M = sorted(glob.glob("curvas_multiples/*.npz")); hay = {os.path.basename(f) for f in M}
    U = [f for f in sorted(glob.glob("curvas/*.npz")) if os.path.basename(f) not in hay]
    with Pool(4) as p: R = p.map(job, sorted(M + U, key=lambda f: -os.path.getsize(f)), chunksize=2)
    for d in R:
        t = S[d["nombre"]]; q = [v / d["dt_ms"] for v in t]; d.update(catalogo=len(t), esperado=esperado(q), separaciones_ms=np.round(np.diff(t), 1).tolist())
        if len(t) > 1: d["en_su_sitio"] = d["montaje"] == "intensidad" and en_su_sitio(np.load(f"curvas_multiples/{d['nombre']}.npz")["x"], q)
    json.dump(R, open("prueba_multiples.json", "w"), indent=1)
    var, uno = [d for d in R if d["catalogo"] > 1], [d for d in R if d["catalogo"] == 1]
    for nom, g in (("conteo seguro", lambda d: d["seguro"]), ("conteo dudoso", lambda d: not d["seguro"])):
        v, u = [d for d in var if g(d)], [d for d in uno if g(d)]; sep = [d for d in v if d["esperado"] > 1]; peg = [d for d in v if d["esperado"] == 1]
        print(f"\n== {nom}: {len(v)} con varios subpulsos, {len(u)} de uno solo")
        print(f"  igual al catalogo: {sum(d['agente'] == d['catalogo'] for d in v)}/{len(v)}   igual a lo esperado: {sum(d['agente'] == d['esperado'] for d in v)}/{len(v)}")
        print(f"  separables (>= 8 puntos): ve varios en {sum(d['agente'] > 1 for d in sep)}/{len(sep)}, conteo exacto {sum(d['agente'] == d['esperado'] for d in sep)}/{len(sep)}, exacto y en su sitio {sum(d['agente'] == d['esperado'] and d['en_su_sitio'] for d in sep)}/{len(sep)}")
        print(f"  pegados (< 8 puntos): los cuenta como uno en {sum(d['agente'] == 1 for d in peg)}/{len(peg)}")
        print(f"  de un solo pulso: dice varios (error) en {sum(d['agente'] > 1 for d in u)}/{len(u)}")
        if nom == "conteo seguro":
            for d in sorted(v, key=lambda d: -d["fuerza"]): print("   ", d["nombre"], "catalogo", d["catalogo"], "esperado", d["esperado"], "agente", d["agente"], "| fuerza", d["fuerza"], d["montaje"], "| en su sitio", d["en_su_sitio"], "| separaciones ms", d["separaciones_ms"])

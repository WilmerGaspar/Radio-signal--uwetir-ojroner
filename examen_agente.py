"""Examen del agente con datos que NO se usaron para ajustarlo."""
import glob, json, collections, numpy as np
from multiprocessing import Pool
from agente_raw import AgenteRaw
from motor_roseta import generar_senal_roseta

def casos():
    F = sorted(glob.glob("curvas/*.npz")); P = np.random.default_rng(99).permutation(len(F)); C = []; rng = np.random.default_rng(2029)   # semilla nueva: con 5, 2027 y 2028 se hallaron y corrigieron fallas
    for f in [F[i] for i in P[33:]]:                       # los 33 primeros se usaron para ajustar
        d = np.load(f); x, pk = d["x"], int(d["pico"])
        C += [("estallido real", x, None), ("estallido revuelto", rng.permutation(x), None)]
        for s in (x[:max(0, pk - 20)], x[pk + 40:]):
            m = 192 if len(s) >= 192 else 64
            C += [("ruido real CHIME", s[i:i + m], None) for i in range(0, len(s) - m + 1, m)]
    C += [("ruido blanco", rng.standard_normal(192), None) for _ in range(300)]
    for r in (.3, .6, .9):
        for _ in range(100):
            e = rng.standard_normal(292); y = np.zeros(292)
            for i in range(1, 292): y[i] = r * y[i - 1] + e[i]
            C.append((f"ruido con memoria {r}", y[100:], None))
    t = np.arange(192)
    for k in (1, 2, 3, 4):                                 # pulsos con numero conocido
        for sn in (8, 15, 30):
            for _ in range(25):
                c = (np.arange(k) + .5) * 192 / k + rng.uniform(-6, 6, k); p = sum(np.exp(-.5 * ((t - q) / 2.5) ** 2) for q in c)
                C.append((f"{k} pulsos S/N {sn}", rng.standard_normal(192) + p / np.sqrt(np.sum(np.exp(-.5 * (t - 96) ** 2 / 6.25) ** 2)) * sn, k))
    s, _ = generar_senal_roseta(np.linspace(0, 1, 1000))
    for db in (8, 4, 0, -4, -8):
        C += [(f"murcielago {db} dB", s + rng.normal(0, np.sqrt((s ** 2).mean() / 10 ** (db / 10)), 1000), 4) for _ in range(40)]
    return C

def grupo(g): return [(n, k, (r := AgenteRaw().correr(x))["veredicto"], r["medida"] and r["medida"]["picos_morse"], r["medida"] and r["medida"].get("con_forma")) for n, x, k in g]

if __name__ == "__main__":
    G = collections.defaultdict(list)
    for c in casos(): G[len(c[1])].append(c)
    with Pool(4) as p: R = [q for z in p.map(grupo, sorted(G.values(), key=lambda g: -len(g[0][1])), chunksize=1) for q in z]
    T = collections.OrderedDict()
    for n, k, v, pk, fo in R: T.setdefault(n, []).append((k, v, pk, fo))
    out = {}
    for n, q in T.items():
        c = collections.Counter(v for _, v, _, _ in q); N = len(q); fo = sum(bool(z[3]) for z in q) / N; ok = [pk == k for k, v, pk, _ in q if k and v == "SENAL"]
        out[n] = dict(n=N, **{v: c[v] / N for v in ("SENAL", "DUDOSA", "RUIDO", "NO CONFIABLE")}, con_forma=fo, picos_bien=float(np.mean(ok)) if ok else None)
        print(f"{n:24} n={N:3} | " + " ".join(f"{v} {100*c[v]/N:5.1f}%" for v in ("SENAL", "DUDOSA", "RUIDO", "NO CONFIABLE")) + f" | con forma {100*fo:3.0f}%" + (f" | cuenta bien los picos {100*np.mean(ok):.0f}% (de {len(ok)})" if ok else ""))
    json.dump(out, open("examen_agente.json", "w"), indent=1)

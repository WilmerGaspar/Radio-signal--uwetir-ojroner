"""Prueba de Takens con estallidos reales. Reglas escritas ANTES de ver los resultados:
- ventana de 32 puntos centrada en el pico; ruido = ventanas de 32 puntos del MISMO archivo,
  lejos del estallido (20 puntos antes, 40 despues del pico).
- umbral con 5% de falsas alarmas (hay pocas ventanas de ruido reales para medir bien 1%).
- control: el mismo estallido con los puntos barajados en el tiempo."""
import glob, json, csv, numpy as np
from multiprocessing import Pool
from frb_takens import *
FPR_REAL = 0.05

def load(f):
    d = np.load(f); x = d["x"]; pk = int(d["pico"]); n = len(x)
    a = min(max(0, pk - W // 2), n - W); on = x[a:a + W]
    noise = [x[i:i + W] for i in range(0, pk - 20 - W + 1, W)] + [x[i:i + W] for i in range(pk + 40, n - W + 1, W)]
    return f.split("/")[-1][:-4], on, noise, float(d["dt_ms"]), int(d["n_recorte"])

if __name__ == "__main__":
    D = [load(f) for f in sorted(glob.glob("curvas/*.npz"))]
    rng = np.random.default_rng(7)
    on = [d[1] for d in D]; noise = [w for d in D for w in d[2]]
    shuf = [rng.permutation(w) for w in on for _ in range(5)]
    with Pool(4) as p: son, sno, ssh = p.map(score_all, [on, noise, shuf])
    print(len(on), "estallidos;", len(noise), "ventanas de ruido; dt", sorted({round(d[3], 3) for d in D}), "; puntos del recorte (mediana)", np.median([d[4] for d in D]))
    q = np.random.default_rng(1); out = {}
    for k in MEASURES:
        th = threshold(sno[k], FPR_REAL); det = son[k] > th
        bs = [(son[k][q.integers(0, len(on), len(on))] > threshold(sno[k][q.integers(0, len(noise), len(noise))], FPR_REAL)).mean() for _ in range(2000)]
        out[k] = dict(umbral=th, detecta=float(det.mean()), ic95=[float(v) for v in np.quantile(bs, [.025, .975])], barajado=float((ssh[k] > th).mean()), auc=auc(son[k], sno[k]))
        print(k, {a: (np.round(b, 3).tolist()) for a, b in out[k].items()})
    np.savez("puntajes.npz", nombres=[d[0] for d in D], **{f"on_{k}": son[k] for k in son}, **{f"ruido_{k}": sno[k] for k in sno}, **{f"baraj_{k}": ssh[k] for k in ssh})
    json.dump(out, open("resultados.json", "w"), indent=1)

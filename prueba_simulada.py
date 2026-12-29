import json, numpy as np
from multiprocessing import Pool
from frb_takens import *

def pulse(width_ms, snr, rng):
    t = np.arange(W); c = W / 2 + rng.uniform(-3, 3)
    s = width_ms / DT_MS / 2.355
    fine = (np.arange(W * 20) + .5) / 20 - .5
    p = np.exp(-.5 * ((fine - c) / s) ** 2).reshape(W, 20).mean(1)
    return p / np.sqrt((p ** 2).sum()) * snr       # S/N de filtro perfecto

def job(a):
    width, snr, seed, n = a
    rng = np.random.default_rng(seed)
    noise = rng.standard_normal((n, W))
    if width is None:
        return a, score_all(noise)
    sig = noise + np.array([pulse(width, snr, rng) for _ in range(n)])
    return a, dict(score_all(sig), **{k + "_barajado": v for k, v in score_all(rng.permuted(sig, axis=1)).items()})

if __name__ == "__main__":
    jobs = [(None, 0, 1000 + i, 1000) for i in range(8)]
    grid = [(w, s) for w in (1, 3, 5, 10, 20) for s in (6, 9, 12, 20, 40)]
    jobs += [(w, s, 10 + i, 400) for i, (w, s) in enumerate(grid)]
    with Pool(4) as p: out = p.map(job, jobs, chunksize=1)
    noise = {k: np.concatenate([o[1][k] for o in out if o[0][0] is None]) for k in MEASURES}
    thr = {k: threshold(v) for k, v in noise.items()}
    res = []
    print("umbral 1%:", {k: round(v, 3) for k, v in thr.items()})
    print("ancho  S/N | lazo  orden clasico | barajado: lazo orden clasico   (% detectado con 1% de falsas alarmas)")
    for a, sc in out:
        if a[0] is None: continue
        r = {k: float((sc[k] > thr[k.split('_')[0]]).mean()) for k in sc}
        res.append(dict(ancho_ms=a[0], snr=a[1], **r))
        print(f"{a[0]:4} ms {a[1]:4} | {r['lazo']*100:4.0f} {r['orden']*100:6.0f} {r['clasico']*100:7.0f} | {r['lazo_barajado']*100:13.0f} {r['orden_barajado']*100:5.0f} {r['clasico_barajado']*100:7.0f}")
    json.dump(dict(umbral=thr, resultados=res), open("simulacion.json", "w"), indent=1)

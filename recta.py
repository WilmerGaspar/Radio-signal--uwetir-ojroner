"""H4: el eco es una recta que pasa por el origen en la figura de Takens, y su angulo dice cuanto dura."""
import json, numpy as np
from scipy.stats import spearmanr
from leyes import *
def pendiente(x, pk, M=15, lag=LAG):
    i = np.arange(pk + 1, min(pk + 1 + M, len(x) - lag)); return x[i + lag].sum() / x[i].sum()
def tau_geo(m, dt, lag=LAG): return -lag * dt / np.log(m) if 0 < m < 1 else float("nan")
if __name__ == "__main__":
    T = [d for d in json.load(open("confirmacion.json"))["estallidos"] if d["fuerza"] >= 15 and d["tau_oficial"] >= 2]; R = []
    for d in T:
        z = np.load(f"curvas_bandas/{d['nombre']}.npz"); x = z["x"]; dt = float(z["dt_ms"]); m = pendiente(x, pico(x)); r = x[::-1]; mi = pendiente(r, pico(r))
        R.append(dict(nombre=d["nombre"], tau600=d["tau_oficial"] * (400.2 / 600) ** 4, pendiente=float(m), tau_geo=float(tau_geo(m, dt)), tau_alreves=float(tau_geo(mi, dt)), dt=dt))
    A = np.array([[r["tau600"], r["tau_geo"], r["tau_alreves"]] for r in R]); ok = np.isfinite(A[:, 1]); s = spearmanr(A[ok, 0], A[ok, 1]); ov = np.isfinite(A[:, 2]); q = spearmanr(A[ov, 0], A[ov, 2])
    g = np.random.default_rng(0); B = A[ok]; bs = [spearmanr(*B[g.integers(0, len(B), len(B)), :2].T)[0] for _ in range(4000)]; rz = np.percentile(B[:, 1] / B[:, 0], [25, 50, 75])
    out = dict(n=len(R), validos=int(ok.sum()), rho=float(s[0]), p=float(s[1]), ic95=[float(v) for v in np.quantile(bs, [.025, .975])], razon_cuartiles=[float(v) for v in rz], control_alreves=dict(rho=float(q[0]), p=float(q[1]), n=int(ov.sum())))
    print(json.dumps(out)); json.dump(dict(resumen=out, estallidos=R), open("recta.json", "w"), indent=1)

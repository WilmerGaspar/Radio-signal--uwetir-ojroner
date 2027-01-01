"""Las tres leyes: flecha del tiempo (H1, H2), eco contra frecuencia (H3) y cuantos hay de cada brillo."""
import glob, json, os, numpy as np      # glob, json, os, binomtest, spearmanr y leer_catalogo no se usan aqui, pero otros programas los toman con "from leyes import *"
from multiprocessing import Pool
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from scipy.special import erfcx, erfc
from scipy.stats import binomtest, spearmanr
from agente_raw import fuerza
from comparar_catalogo import leer_catalogo
LAG, H = 2, 30
NU = np.arange(425, 800, 50.)

def flecha(x, pk):
    a, b = max(0, pk - H), min(len(x), pk + H + 1); d = x[a + LAG:b] - x[a:b - LAG]
    return float((d ** 3).sum() / (d ** 2).sum() ** 1.5 * np.sqrt(len(d)))
def pico(x): return int(gaussian_filter1d(x, 1).argmax())

def eco(t, t0, s, tau):
    """Pulso gaussiano de ancho s seguido de un eco exponencial tau (area 1)."""
    u = (s / tau - (t - t0) / s) / np.sqrt(2); g = -.5 * ((t - t0) / s) ** 2
    with np.errstate(over="ignore", invalid="ignore"):
        return np.where(u > -5, np.exp(g) * erfcx(np.maximum(u, -5)), np.exp(np.minimum(s ** 2 / (2 * tau ** 2) - (t - t0) / tau, 50)) * erfc(np.minimum(u, 0))) / (2 * tau)
def eco_medido(t, dt, t0, s, tau):       # promedio dentro de cada punto
    q = (np.arange(5) + .5) / 5 - .5; return np.mean([eco(t + z * dt, t0, s, tau) for z in q], 0)

def ajustar_eco(B, dt, tau0):
    """Ajusta las 8 bandas a la vez: mismo ancho, amplitud y llegada libres, eco = tau600 (nu/600)^alfa."""
    tot = np.nansum(B, 0); pk = pico(tot); m = int(max(25, 8 * tau0 / dt)); a, b = max(0, pk - 20), min(B.shape[1], pk + m); t = np.arange(a, b) * dt
    ok = [i for i in range(8) if np.isfinite(B[i]).all() and fuerza(B[i], "intensidad") >= 8]
    if len(ok) < 4: return None
    Y = np.array([B[i, a:b] for i in ok]); nu = NU[ok]
    def modelo(p):
        s, tau, al = np.exp(p[0]), np.exp(p[1]), p[2]; M = np.array([eco_medido(t, dt, pk * dt + q, s, np.clip(tau * (n / 600) ** al, .02, 500)) for n, q in zip(nu, p[3:])])
        A = np.maximum((M * Y).sum(1) / ((M ** 2).sum(1) + 1e-12), 0); return A[:, None] * M      # amplitud exacta
    mejor = None
    for al0 in (-2., -5.):
        for f in (.5, 1.5):
            try: r = least_squares(lambda p: (modelo(p) - Y).ravel(), np.r_[np.log(max(.4, .15 * tau0)), np.log(tau0 * f), al0, np.full(len(ok), -.5 * tau0)], loss="soft_l1", f_scale=3, max_nfev=80, bounds=(np.r_[np.log(.1), np.log(.05), -12, np.full(len(ok), -15 - 2 * tau0)], np.r_[np.log(30), np.log(300), 6, np.full(len(ok), 15.)]))
            except Exception: continue
            if mejor is None or r.cost < mejor.cost: mejor = r
    if mejor is None: return None
    try: err = float(np.sqrt(np.linalg.inv(mejor.jac.T @ mejor.jac)[2, 2]))
    except np.linalg.LinAlgError: return None
    p = mejor.x; return dict(alfa=float(p[2]), err=err, tau600=float(np.exp(p[1])), ancho=float(np.exp(p[0])), bandas=len(ok), chi2=float(((modelo(p) - Y) ** 2).mean()))

def _sim(a):
    al, tau, sn, k = a; r = np.random.default_rng(k); dt = .98304; t = np.arange(192) * dt; B = []
    for n in NU: M = eco_medido(t, dt, 90 + r.normal(0, .3), .8, tau * (n / 600) ** al); B.append(M / np.sqrt((M ** 2).sum()) * sn * r.uniform(.6, 1.4) + r.standard_normal(192))
    f = ajustar_eco(np.array(B), dt, tau); return a[:3], f and f["alfa"], f and f["err"]
def calibrar():
    C = [(al, tau, sn) for al in (0, -2, -4) for tau, sn in ((3, 12), (10, 20))]
    with Pool(3) as p: R = p.map(_sim, [(*c, 100 * i + k) for i, c in enumerate(C) for k in range(14)], chunksize=2)
    for c in C: v = [(a, e) for q, a, e in R if q == c and a is not None]; print("eco simulado: exponente real", c[0], "tau", c[1], "S/N por banda", c[2], "-> medido (mediana)", round(float(np.median([a for a, _ in v])), 2), "dispersion", round(float(np.std([a for a, _ in v])), 2), "error declarado", round(float(np.median([e for _, e in v])), 2), "n", len(v))
if __name__ == "__main__": calibrar()

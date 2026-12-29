"""Geometria de Takens para rafagas rapidas de radio (FRB), con controles.

Ajustes FIJADOS el 2026-12-29, antes de abrir cualquier dato real de CHIME.
No cambiarlos despues de ver los datos sin decirlo en el informe.
"""
import numpy as np

DT_MS = 0.98304        # una medida cada 0.983 ms (CHIME/FRB intensidad)
W = 32                 # puntos por ventana
M = 3                  # dimension del embebido
TAUS = (1, 2, 3)       # retardos que se prueban (se toma el maximo)
WIDTHS = (1, 2, 3, 4, 6, 8, 12)   # anchos del filtro clasico
FPR = 0.01             # falsas alarmas permitidas: 1 de cada 100

def embed(x, m=M, tau=1):
    n = len(x) - (m - 1) * tau
    return np.stack([x[i * tau:i * tau + n] for i in range(m)], axis=1)

def zscore(x):
    s = x.std()
    return (x - x.mean()) / (s if s > 0 else 1.0)

def geo_loop(x):
    """Medida principal: tamano del mayor lazo (H1) de la figura de Takens."""
    from ripser import ripser
    z, best = zscore(x), 0.0
    for tau in TAUS:
        d = ripser(embed(z, tau=tau), maxdim=1)["dgms"][1]
        if len(d):
            best = max(best, float((d[:, 1] - d[:, 0]).max()))
    return best

def geo_order(x):
    """Medida secundaria: que tan alargada (ordenada) es la figura, 1/3 a 1."""
    z = zscore(x)
    best = 0.0
    for tau in TAUS:
        e = embed(z, tau=tau)
        ev = np.linalg.eigvalsh(np.cov(e.T))
        best = max(best, float(ev[-1] / ev.sum()))
    return best

def boxcar(x, sigma=1.0):
    """Metodo clasico: mejor senal/ruido con filtros de caja. x con linea base 0."""
    c = np.concatenate([[0.0], np.cumsum(x)])
    return max(float(((c[w:] - c[:-w]) / (np.sqrt(w) * sigma)).max()) for w in WIDTHS)

MEASURES = {"lazo": geo_loop, "orden": geo_order, "clasico": boxcar}

def score_all(windows):
    return {k: np.array([f(w) for w in windows]) for k, f in MEASURES.items()}

def threshold(noise_scores, fpr=FPR):
    return float(np.quantile(noise_scores, 1 - fpr))

def auc(sig, noise):
    from scipy.stats import rankdata
    r = rankdata(np.concatenate([sig, noise]))
    n, m = len(sig), len(noise)
    return float((r[:n].sum() - n * (n + 1) / 2) / (n * m))

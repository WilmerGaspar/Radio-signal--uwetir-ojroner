"""Espectro infrarrojo de UGC 10667 con los recortes de SPHEREx (NASA): luz dentro de un circulo menos el cielo de alrededor."""
import json, numpy as np
from photutils.aperture import CircularAperture
D = np.load("spherex_ugc10667.npz"); PIX = (6.15 / 206265) ** 2 * 1e9   # MJy/sr por pixel -> mJy
MALAS = sum(1 << b for b in (0, 1, 2, 6, 7, 9, 10, 11, 14, 15, 17, 19, 20)); FUENTE = 1 << 21; Z = 0.03122

def medir(i, dx=0, dy=0, r=3.5):
    """Flujo (mJy), error y longitud de onda de una imagen, en el centro corrido (dx, dy)."""
    I, V, F = (D[k][i] for k in "IVF"); x, y = D["px"][i] + dx, D["py"][i] + dy
    yy, xx = np.mgrid[:29, :29]; d = np.hypot(xx - x, yy - y); mal = (F & MALAS != 0) | ~np.isfinite(I) | ~(V > 0)
    dg = np.hypot(xx - D["px"][i], yy - D["py"][i]); c = (dg > 7) & (dg < 14) & (d > r + 1) & ~mal
    for _ in range(4): m, s = np.median(I[c]), 1.4826 * np.median(np.abs(I[c] - np.median(I[c]))); c &= np.abs(I - m) < 3 * s
    A = np.c_[np.ones(c.sum()), xx[c] - x, yy[c] - y]; p = np.linalg.lstsq(A, I[c], rcond=None)[0]; J = I - (p[0] + p[1] * (xx - x) + p[2] * (yy - y))
    w = CircularAperture((x, y), r).to_mask(method="exact").to_image((29, 29)); w = np.zeros((29, 29)) if w is None else w
    if w.sum() < .98 * np.pi * r * r or c.sum() < 60 or (w * mal).sum() > .06 * w.sum() or (mal & (d < 2)).any(): return None   # un pixel malo en el centro falsea la medida
    J = np.where(mal, 0, J); V = np.where(mal, 0, V)
    f = (J * w).sum() * PIX * w.sum() / (w * ~mal).sum(); e = np.sqrt((V * w * w * ~mal).sum() + (w.sum() * s) ** 2 / c.sum()) * PIX
    lam = (D["onda"][i] * w).sum() / w.sum(); return lam, f, e, (D["ancho"][i] * w).sum() / w.sum()

LINEAS = {"[S III] 0.907": .9071, "[S III] 0.953": .9533, "He I 1.083": 1.0833, "[Fe II] 1.257": 1.2570, "Pa-beta 1.282": 1.2822, "[Fe II] 1.644": 1.6440, "Pa-alfa 1.875": 1.8756, "H2 2.122": 2.1218, "Br-gamma 2.166": 2.1661, "PAH 3.3": 3.29, "Br-alfa 4.052": 4.0523, "CO 4.67": 4.67}
SIS = .012   # calibracion entre imagenes, de la dispersion en tramos lisos

def linea(S, l0, extra=0., lado=4.):
    """Altura de una linea (mJy) en l0 sobre un fondo parabolico local, y su error. extra: ancho propio de la linea (FWHM, micras)."""
    an = np.hypot(np.interp(l0, S[:, 0], S[:, 3]), extra); k = np.abs(S[:, 0] - l0) < lado * an; T = S[k]
    if k.sum() < 9: return None
    d = T[:, 0] - l0; an_i = np.hypot(T[:, 3], extra); g = np.exp(-4 * np.log(2) * (d / an_i) ** 2)
    if g.max() < .5 or (d < -an).sum() < 3 or (d > an).sum() < 3: return None
    A = np.c_[g, np.ones(len(d)), d / an, (d / an) ** 2]; e = np.hypot(T[:, 2], SIS * T[:, 1])
    C = np.linalg.inv((A / e[:, None] ** 2).T @ A); p = C @ (A.T @ (T[:, 1] / e ** 2)); r = (T[:, 1] - A @ p) / e
    chi = (r * r).sum() / (len(d) - 4); return p[0], np.sqrt(C[0, 0] * max(1, chi)), p[1], chi, k.sum()

if __name__ == "__main__":
    M = [medir(i) for i in range(len(D["I"]))]; S = np.array([m for m in M if m]); S = S[np.argsort(S[:, 0])]; print(len(S), "medidas buenas de", len(M), "sin valor:", int((~np.isfinite(S)).any(1).sum()))
    np.savetxt("espectro_ugc10667.csv", S, "%.5g", ",", header="micras,mJy,error_mJy,ancho_micras", comments="")
    print("a z = 0.03122"); lam = lambda l: l * (1 + Z)
    for n, l in LINEAS.items():
        q = linea(S, lam(l), .045 if "PAH" in n else 0.); print(n, "sin datos" if q is None else f"altura {q[0]:+.3f} +- {q[1]:.3f} mJy = {q[0]/q[1]:+.1f} sigma, {100*q[0]/q[2]:+.1f}% del fondo, chi {q[3]:.1f}, n {q[4]}")
    W = np.arange(.78, 4.9, .01); lib = [w for w in W if min(abs(w / lam(l) - 1) for l in LINEAS.values()) > .035]
    for a, b in ((.78, 1.8), (1.8, 3.7), (3.7, 4.9)):
        t = [linea(S, w) for w in lib if a <= w < b]; t = np.array([q[0] / q[1] for q in t if q]); print(f"donde no hay lineas {a}-{b}: n {len(t)} media {t.mean():+.2f} dispersion {t.std():.2f} max {t.max():.1f} min {t.min():.1f}")

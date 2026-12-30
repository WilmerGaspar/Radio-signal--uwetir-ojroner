"""Atomos de la galaxia UGC 10667 en los mapas de SDSS-MaNGA (archivo MAST de la NASA).
Percolacion: con las casillas a mas de 3 sigmas, tamano de la isla mas grande; el control es la isla mas grande en negativo (donde solo hay ruido)."""
import json, os, sys, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import label
from bajar_spherex import curl
URL = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:SDSS/manga/11984/12701/manga-11984-12701-MAPS-HYB10-MILESHC-MASTARSSP.fits.gz"
ATOMOS = {"Hidrógeno": "Ha-6564", "Oxígeno": "OIII-5008", "Nitrógeno": "NII-6585", "Azufre": "SII-6718", "Neón": "NeIII-3869", "Argón": "ArIII-7137", "Helio": "HeI-5877"}   # la isla del argon queda pegada al borde del campo: no cuenta como argon

def isla(Q, u=3):
    L, n = label(np.nan_to_num(Q, nan=-9) > u); return int(np.bincount(L.ravel())[1:].max()) if n else 0

if __name__ == "__main__":
    t = sys.argv[1] if len(sys.argv) > 1 else "manga.fits.gz"
    if not os.path.exists(t): curl(URL, "-o", t)
    h = fits.open(t); H = h["EMLINE_SFLUX"].header; c = {v: int(k[1:]) - 1 for k, v in H.items() if k[0] == "C" and k[1:].isdigit()}
    S, I, M = (h["EMLINE_SFLUX" + k].data for k in ("", "_IVAR", "_MASK")); G, GM = h["EMLINE_GFLUX"].data, h["EMLINE_GFLUX_MASK"].data; campo = h["SPX_SNR"].data > 0
    ny, nx = campo.shape; yy, xx = np.mgrid[:ny, :nx]; ra, de = WCS(H).celestial.all_pix2world(xx, yy, 0); E = (ra - 255.6624957) * 3600 * np.cos(np.radians(21.5768)); N = (de - 21.576778) * 3600; R = {"islas": {}}; sal = {}
    f = lambda l: float(G[c[l]][(GM[c[l]] & (1 << 30) == 0)].sum())   # flujo total, 1e-17 erg/s/cm2
    for a, l in ATOMOS.items():
        k = c[l]; ok = (M[k] & (1 << 30) == 0) & (I[k] > 0); s = np.where(ok, S[k], np.nan); q = s * np.sqrt(np.where(ok, I[k], 0)); R["islas"][a] = dict(linea=l, isla=isla(q), ruido=isla(-q), casillas=int(ok.sum())); sal[l] = s.astype("f4"); sal[l + "_q"] = q.astype("f4")
    Ha, Hb = f("Ha-6564"), f("Hb-4862"); ext = 1.97 * np.log10(Ha / Hb / 2.86) * 2.53; Lh = Ha * 1e-17 * 10 ** (.4 * ext) * 4 * np.pi * (138.03 * 3.0857e24) ** 2
    R["estrellas_nuevas_por_ano"] = 4.98e-42 * Lh   # misma receta que el articulo de la galaxia
    o3n2 = lambda k: np.log10(np.nansum(sal["OIII-5008"][k]) / np.nansum(np.where(k, S[c["Hb-4862"]], 0)) / (np.nansum(sal["NII-6585"][k]) / np.nansum(sal["Ha-6564"][k])))
    sol = lambda k: float(10 ** (8.73 - .32 * o3n2(k) - 8.69)); r = np.hypot(E, N); R["oxigeno_respecto_al_sol"] = {"centro": sol(campo & (r < 3)), "orilla_este": sol(campo & (E > 9)), "orilla_oeste": sol(campo & (E < -9)), "todo": sol(campo)}
    X = h["SPECINDEX"].header; ix = {v: int(k[1:]) - 1 for k, v in X.items() if k[0] == "C" and k[1:].isdigit()}; V, VI, VM = (h["SPECINDEX" + k].data for k in ("", "_IVAR", "_MASK"))
    R["en_las_estrellas_angstrom"] = {}
    for a, l in (("Magnesio", "Mgb"), ("Hierro", "Fe5270"), ("Sodio", "NaD"), ("Calcio", "CaII2")):
        k = (VM[ix[l]] & (1 << 30) == 0) & (VI[ix[l]] > 0) & (r < 3); w = VI[ix[l]][k]; R["en_las_estrellas_angstrom"][a] = [float((V[ix[l]][k] * w).sum() / w.sum()), float(np.std(V[ix[l]][k]))]
    np.savez_compressed("atomos_ugc10667.npz", E=E.astype("f4"), N=N.astype("f4"), campo=campo, **sal); json.dump(R, open("atomos.json", "w"), indent=1, ensure_ascii=False); print(json.dumps(R, indent=1, ensure_ascii=False))

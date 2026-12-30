"""Vio algo Fermi (rayos gamma, NASA) cuando llego FRB20190425A? Suma los detectores que miraban hacia alla, de 50 a 300 keV.
Se prueba con las dos horas publicadas: 10:46:33 (articulos) y 10:47:50.6 (mjd_inf del Catalogo 2). No se pudo aclarar cual es la buena."""
import json, os, sys, numpy as np
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from bajar_spherex import curl, RA, DEC
B = "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/daily/2019/04/25/current/"; D = sys.argv[1] if len(sys.argv) > 1 else "fermi"
NAI = dict(n0=(45.89, 20.58), n1=(45.11, 45.31), n2=(58.44, 90.21), n3=(314.87, 45.24), n4=(303.15, 90.27), n5=(3.35, 89.79), n6=(224.93, 20.43), n7=(224.62, 46.18), n8=(236.61, 89.97), n9=(135.19, 45.55), na=(123.73, 90.42), nb=(183.74, 90.32))
u = lambda az, ze: np.array([np.sin(np.radians(ze)) * np.cos(np.radians(az)), np.sin(np.radians(ze)) * np.sin(np.radians(az)), np.cos(np.radians(ze))])
def baja(a):
    if not os.path.exists(f"{D}/{a[1]}"): curl(B + a[0], "-o", f"{D}/{a[1]}")

def mira(T0):
    p = fits.open(f"{D}/pos.fit")["GLAST POS HIST"].data; i = np.abs(p["SCLK_UTC"] - T0).argmin(); x, y, z, w = (p[f"QSJ_{k}"][i] for k in (1, 2, 3, 4)); pos = np.array([p[f"POS_{k}"][i] for k in "XYZ"]); r = np.linalg.norm(pos)
    M = np.array([[x*x - y*y - z*z + w*w, 2*(x*y - z*w), 2*(x*z + y*w)], [2*(x*y + z*w), -x*x + y*y - z*z + w*w, 2*(y*z - x*w)], [2*(x*z - y*w), 2*(y*z + x*w), -x*x - y*y + z*z + w*w]])
    s = u(RA, 90 - DEC); A = {k: float(np.degrees(np.arccos(u(*q) @ (M.T @ s)))) for k, q in NAI.items()}; F = [k for k in A if A[k] < 61]; C = 0
    for k in F:
        f = fits.open(f"{D}/c_{k}.pha"); e = f["EBOUNDS"].data; S = f["SPECTRUM"].data; m = np.abs(S["TIME"] - T0) < 160; C = C + S["COUNTS"][m][:, (e["E_MIN"] >= 49) & (e["E_MAX"] <= 320)].sum(1).astype(float); t = S["TIME"][m] + .128 - T0
    R = dict(angulo_a_la_tierra=float(np.degrees(np.arccos(s @ -pos / r))), borde_de_la_tierra=float(np.degrees(np.arcsin(6371e3 / r))), detectores={k: round(A[k]) for k in sorted(F, key=A.get)}, sigmas={})
    for w in (.256, 1.024, 4.096):
        n = round(w / .256); c, tm = np.convolve(C, np.ones(n), "valid"), np.convolve(t, np.ones(n) / n, "valid"); L = np.abs(tm) > w + 12; P = np.polynomial.Polynomial.fit(tm[L], c[L], 3); q = (c - P(tm)) / np.sqrt(P(tm)); j = np.abs(tm) < max(w / 2, .13)
        R["sigmas"][str(w)] = dict(en_el_golpe=float(q[j].max()), max_de_5_antes_a_30_despues=float(q[(tm > -5) & (tm < 30)].max()), dispersion=float(q[L].std()), fondo=float(P(0)))
    area = 100 * sum(np.cos(np.radians(A[k])) for k in F); lim = 5 * np.sqrt(R["sigmas"]["1.024"]["fondo"]) / area * 120 * 1.602e-9   # aproximado: 100 cm2 por detector y 120 keV por foton
    R["limite_5_sigmas_1s_erg_cm2"] = float(lim); R["limite_energia_erg_a_138_Mpc"] = float(lim * 4 * np.pi * (138.03 * 3.0857e24) ** 2); return R

if __name__ == "__main__":
    os.makedirs(D, exist_ok=True)
    with ThreadPoolExecutor(6) as ex: list(ex.map(baja, [("glg_poshist_all_190425_v01.fit", "pos.fit")] + [(f"glg_ctime_{k}_190425_v00.pha", f"c_{k}.pha") for k in NAI]))
    d = (58598 - 51910) * 86400 + 5; R = {"10:46:33.0": mira(d + 38793), "10:47:50.6": mira(d + .449891354714 * 86400)}; json.dump(R, open("fermi.json", "w"), indent=1); print(json.dumps(R, indent=1))

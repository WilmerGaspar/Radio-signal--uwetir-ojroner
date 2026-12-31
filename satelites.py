"""Vieron algo los satelites de rayos X y gamma cuando llegaron los dos estallidos que no siguen el -4?
FRB20210922E: Fermi/GBM (fotones uno por uno) y Swift/BAT (cuentas). FRB20200401B: INTEGRAL/SPI-ACS (cuentas de todo el cielo); a Fermi se lo tapaba la Tierra y Swift apuntaba a otro lado.
Hora: mjd_inf del Catalogo 2 (UTC en CHIME, frecuencia infinita), corregida por el viaje de la luz hasta cada satelite. Las sigmas se miden con los mismos datos, de 20 a 150 s del golpe.
Uso: python3 satelites.py [carpeta]   (baja unos 180 MB de la NASA a la carpeta; escribe satelites.json)"""
import json, os, subprocess, sys, numpy as np
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.coordinates import EarthLocation
import astropy.units as U
from comparar_catalogo import leer_catalogo
from fermi_gamma import NAI, u
iers.conf.auto_download = False; iers.conf.auto_max_age = None
D = sys.argv[1] if len(sys.argv) > 1 else "satelites"; H = "https://heasarc.gsfc.nasa.gov/FTP/"; G = H + "fermi/data/gbm/daily/"; S = H + "swift/data/obs/2021_09/01073893002/"; I = H + "integral/data/"
URL = [G + "2021/09/22/current/glg_poshist_all_210922_v00.fit", G + "2020/04/01/current/glg_poshist_all_200401_v01.fit"] + [G + f"2021/09/22/current/glg_tte_{k}_210922_11z_v00.fit.gz" for k in ("n8", "n7", "n6")] + [S + "bat/rate/sw01073893002brtms.lc.gz", S + "bat/rate/sw01073893002brtqd.lc.gz", S + "auxil/sw01073893002sao.fits.gz", I + "scw/2211/221100960010.001/spi_acs.fits.gz", I + "aux/adp/2211.001/orbit_historic.fits.gz", I + "aux/adp/2211.001/time_correlation.fits.gz"]
ab = lambda f: fits.open(f"{D}/{f}")

def chime(mjd): return EarthLocation(lat=49.3207 * U.deg, lon=-119.6236 * U.deg, height=545 * U.m).get_gcrs_posvel(Time(mjd, format="mjd", scale="utc"))[0].xyz.to_value(U.km)

def busca(t, y, dt, anchos):
    o = {}
    for w in anchos:
        n = max(1, round(w / dt)); c, tm = np.convolve(y, np.ones(n), "valid"), np.convolve(t, np.ones(n) / n, "valid"); k = np.abs(tm) < 150; c, tm = c[k], tm[k]; L = np.abs(tm) > 20; P = np.polynomial.Polynomial.fit(tm[L], c[L], 3); z = (c - P(tm)); s = z[L].std(); z = z / s; j = np.abs(tm) <= max(w / 2, dt)
        o[f"{n * dt:.3f}"] = dict(fondo=round(float(P(0)), 1), sigmas_en_el_golpe=round(float(z[np.abs(tm).argmin()]), 2), max_encima_del_golpe=round(float(z[j].max()), 2), max_a_10_s=round(float(z[np.abs(tm) < 10].max()), 2), max_lejos=round(float(z[L].max()), 2), cinco_sigmas_en_cuentas=round(float(5 * s)))
    return o

def curva(t, y, dt, w=.256):
    n = round(w / dt); m = np.abs(t) < 10.2; t, y = t[m], y[m]; k = len(y) // n * n; return dict(t=t[:k].reshape(-1, n).mean(1).round(3).tolist(), cuentas=y[:k].reshape(-1, n).sum(1).round(1).tolist())

def fermi_pos(f, mjd, s):
    p = ab(f)["GLAST POS HIST"].data; i = np.abs(p["SCLK_UTC"] - ((mjd - 51910) * 86400 + 5)).argmin(); x, y, z, w = (p[f"QSJ_{k}"][i] for k in (1, 2, 3, 4)); r = np.array([p[f"POS_{k}"][i] for k in "XYZ"]) / 1e3; R = np.linalg.norm(r)
    M = np.array([[x*x - y*y - z*z + w*w, 2*(x*y - z*w), 2*(x*z + y*w)], [2*(x*y + z*w), -x*x + y*y - z*z + w*w, 2*(y*z - x*w)], [2*(x*z - y*w), 2*(y*z + x*w), -x*x - y*y + z*z + w*w]]); a, b = np.degrees(np.arccos(s @ -r / R)), np.degrees(np.arcsin(6371 / R))
    return r, dict(angulo_al_centro_de_la_Tierra=round(float(a), 1), borde_de_la_Tierra=round(float(b), 1), la_Tierra_lo_tapa=bool(a < b), detectores={k: round(float(np.degrees(np.arccos(u(*q) @ (M.T @ s))))) for k, q in NAI.items()})

if __name__ == "__main__":
    os.makedirs(D, exist_ok=True)
    def baja(l):
        f = f"{D}/{os.path.basename(l)}"
        if not os.path.exists(f): subprocess.run(["curl", "-sSfL", "--retry", "3", "-m", "300", "-o", f + ".t", l], check=True); os.replace(f + ".t", f)
    with ThreadPoolExecutor(6) as X: list(X.map(baja, URL))
    C = leer_catalogo(); g = lambda n, k: float(C[n][0][k]); R = {}
    # ---- FRB20210922E
    n = "FRB20210922E"; m = g(n, "mjd_inf"); s = u(g(n, "ra"), 90 - g(n, "dec")); q = chime(m); r, F = fermi_pos("glg_poshist_all_210922_v00.fit", m, s); d = float(-(r - q) @ s / 299792.458); T = (m - 51910) * 86400 + 5 + d; area = 100 * sum(np.cos(np.radians(F["detectores"][k])) for k in ("n8", "n7", "n6")); F["llega_a_Fermi_ms_despues"] = round(d * 1e3, 1); t, e = [], []
    for k in ("n8", "n7", "n6"): f = ab(f"glg_tte_{k}_210922_11z_v00.fit.gz"); v = f["EVENTS"].data; b = f["EBOUNDS"].data; x = v["TIME"] - T; w = np.abs(x) < 200; t.append(x[w]); e.append(np.sqrt(b["E_MIN"] * b["E_MAX"])[v["PHA"][w]])
    t, e = np.concatenate(t), np.concatenate(e)
    for nom, lo, hi, keV in (("8-50 keV", 8, 50, 25), ("50-300 keV", 50, 300, 120)):
        w = (e >= lo) & (e < hi); c, bo = np.histogram(t[w], np.arange(-160.004, 160, .008)); x = (bo[1:] + bo[:-1]) / 2; B = c.sum() / 320; F[nom] = dict(busqueda=busca(x, c.astype(float), .008, (.008, .064, .128, 1.024, 8.192)), limite_5_sigmas_1s_erg_cm2_aproximado=float(f"{5 * np.sqrt(B) / area * keV * 1.602e-9:.1e}"), curva=curva(x, c.astype(float), .008))   # aproximado: 100 cm2 por detector y una energia tipica por foton
    a = ab("sw01073893002sao.fits.gz")[1].data; M = (m - 51910) * 86400 + 27.77116; i = np.abs(a["TIME"] - M).argmin(); r = np.array(a["POSITION"][i]); d = float(-(r - q) @ s / 299792.458); ra, de, ro = (float(a[k][i]) for k in ("RA", "DEC", "ROLL")); x = u(ra, 90 - de); N = np.array([0, 0, 1.]) - x * x[2]; N /= np.linalg.norm(N); E = np.cross([0, 0, 1.], x); E /= np.linalg.norm(E); z = np.cos(np.radians(ro)) * N + np.sin(np.radians(ro)) * E
    B = dict(apuntaba_a=[round(ra, 2), round(de, 2)], separacion=round(float(np.degrees(np.arccos(x @ s))), 1), angulo_al_centro_de_la_Tierra=round(float(np.degrees(np.arccos(s @ -r / np.linalg.norm(r)))), 1), tan_Y=round(float(np.cross(z, x) @ s / (x @ s)), 3), tan_Z=round(float(z @ s / (x @ s)), 3), detector_iluminado="47% (2065 de 4364 cm2, paquete swiftbat)")
    v = ab("sw01073893002brtms.lc.gz")[1].data; t = v["TIME"] - M - d + .032; w = np.abs(t) < 200; y = v["COUNTS"][w][:, 2:4].sum(1).astype(float); B["50-350 keV"] = dict(busqueda=busca(t[w], y, .064, (.064, .128, 1.024, 8.192)), curva=curva(t[w], y, .064))
    v = ab("sw01073893002brtqd.lc.gz")[1].data; t = v["TIME"] - M - d + .8; w = np.abs(t) < 200; B["15-350 keV, cuadrantes 1 a 3"] = busca(t[w], sum(v[f"QUAD{k}_COUNTS"][w].sum(1).astype(float) for k in (1, 2, 3)), 1.6, (1.6, 8.)); c = v["QUAD0_COUNTS"][:, 0].astype(float) > 1000; w = np.abs(t) < 900
    B["ruido"] = dict(nota="El cuadrante 0 tiene ruido propio en 15-25 keV, tambien encima del golpe. Los otros tres estan planos, y una fuente en esa posicion iluminaria mas de un cuadrante.", episodios_en_900_s=int((np.diff(c[w].astype(int)) == 1).sum())); R[n] = dict(Fermi=F, Swift=B, INTEGRAL="sin datos en el archivo a esa hora")
    # ---- FRB20200401B
    n = "FRB20200401B"; m = g(n, "mjd_inf"); s = u(g(n, "ra"), 90 - g(n, "dec")); q = chime(m); _, F = fermi_pos("glg_poshist_all_200401_v01.fit", m, s); J = m + 69.184 / 86400 - 51544; o64 = lambda a: [int(v[0]) << 48 | int(v[1]) << 32 | int(v[2]) << 16 | int(v[3]) for v in a.astype(np.int64)]
    v = ab("time_correlation.fits.gz")[1].data; i = np.abs(v["TIME"] - J).argmin(); k = slice(max(0, i - 300), i + 300); o = o64(v["OB_TIME"][k]); P = np.polyfit([(x - o[0]) / 2**20 for x in o], (v["TIME"][k] - v["ERT_CORRECTION"][k] - J) * 86400, 1); a = ab("orbit_historic.fits.gz")[1].data; r = a["XYZPOS"][np.abs((a["DAYBEG"] + a["DAYEND"]) / 2 - J).argmin()]; d = float(-(r - q) @ s / 299792.458)
    h = ab("spi_acs.fits.gz"); t = np.polyval(P, [(x - o[0]) / 2**20 for x in o64(h["SPI.-OACS-CNV"].data["OB_TIME"])]) - d; y = h["SPI.-OACS-HRW"].data["ACS_RATE"].astype(float); w = np.abs(t) < 200
    R[n] = dict(Fermi=F, Swift="apuntaba a mas de 130 grados", INTEGRAL=dict(distancia_km=round(float(np.linalg.norm(r))), llega_a_INTEGRAL_ms_despues=round(d * 1e3), angulo_al_eje=round(float(np.degrees(np.arccos(s @ u(302.596, 90 + 42.985))))), busqueda=busca(t[w], y[w], .05, (.05, .1, .25, 1., 8.)), curva=curva(t[w], y[w], .05, .25)))
    json.dump(R, open("satelites.json", "w"), indent=0)
    for n in R:
        for k, v in R[n].items(): print(n, k, json.dumps(v if isinstance(v, str) else {a: ({x: y for x, y in b.items() if x != "curva"} if isinstance(b, dict) else b) for a, b in v.items() if a not in ("curva", "detectores")})[:1500])

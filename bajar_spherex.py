"""Baja de IRSA (NASA) los recortes de SPHEREx alrededor de una direccion y los guarda juntos: imagen, varianza, banderas y longitud de onda de cada pixel."""
import csv, io, os, subprocess, sys, tempfile, urllib.parse, numpy as np
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from astropy.wcs import WCS
from scipy.interpolate import RegularGridInterpolator
IRSA = "https://irsa.ipac.caltech.edu"; RA, DEC = 255.66248, 21.57675; N = 29

def curl(url, *a): return subprocess.run(["curl", "-sSfL", "--retry", "4", "--retry-delay", "2", "-m", "120", *a, url], capture_output=True, check=True).stdout
def tap(q): return list(csv.DictReader(io.StringIO(curl(f"{IRSA}/TAP/sync?" + urllib.parse.urlencode(dict(QUERY=q, FORMAT="csv"))).decode())))

def uno(r):
    """El recorte trae su tabla de longitudes de onda en coordenadas del detector completo."""
    fd, t = tempfile.mkstemp(suffix=".fits"); os.close(fd)
    try:
        curl(f"{IRSA}/{r['uri']}?center={RA},{DEC}&size=0.05deg", "-o", t)
        with fits.open(t) as h:
            H = h["IMAGE"].header; I, V, F = (h[k].data.astype("f8" if k != "FLAGS" else "i8") for k in ("IMAGE", "VARIANCE", "FLAGS"))
            Z = h["ZODI"].data.astype("f8"); T = h["WCS-WAVE"].data[0]; ny, nx = I.shape
            x0, y0 = (H[f"CRVAL{i}W"] - H[f"CRPIX{i}W"] for i in (1, 2)); yy, xx = np.mgrid[1:ny + 1, 1:nx + 1]
            val = np.asarray(T["VALUES"]).reshape(len(T["Y"]), len(T["X"]), 2)
            onda = RegularGridInterpolator((T["Y"], T["X"]), val, bounds_error=False, fill_value=None)(np.stack([yy + y0, xx + x0], -1))
            px, py = WCS(H).all_world2pix(RA, DEC, 0); cd = WCS(H).pixel_scale_matrix
            return dict(id=os.path.basename(r["uri"]).split("_spx")[0], mjd=H["MJD-AVG"], I=I, V=V, F=F, Z=Z, onda=onda[..., 0], ancho=onda[..., 1], px=float(px), py=float(py), cd=cd)
    except Exception as e: return dict(id=r["uri"], error=repr(e)[:200])
    finally: os.remove(t)

if __name__ == "__main__":
    D = tap(f"SELECT obs_publisher_did FROM spherex.obscore WHERE obs_collection='spherex_dr1' AND CONTAINS(POINT('ICRS',{RA},{DEC}),s_region)=1")
    D = [d["obs_publisher_did"] for d in D]; L = []
    for k in range(0, len(D), 30):  # el archivo no acepta las tres tablas juntas: se pide por grupos
        L += tap("SELECT a.uri FROM spherex.artifact a JOIN spherex.plane p ON a.planeid=p.planeid WHERE a.producttype='science' AND p.obs_publisher_did IN (" + ",".join(f"'{d}'" for d in D[k:k + 30]) + ")")
    L = sorted({r["uri"]: r for r in L}.values(), key=lambda r: r["uri"])
    print(len(L), "imagenes")
    with ThreadPoolExecutor(16) as ex: S = list(ex.map(uno, L))
    mal = [s for s in S if "error" in s]; S = [s for s in S if "error" not in s]; print(len(S), "bien;", len(mal), "con error", mal[:2])
    B = [s for s in S if s["I"].shape == (N, N)]; print(len(B), f"de {N}x{N};", {s["I"].shape for s in S})
    f4 = lambda k: np.array([s[k] for s in B], "f4")
    np.savez_compressed("spherex_ugc10667.npz", id=[s["id"] for s in B], mjd=[s["mjd"] for s in B], F=np.array([s["F"] for s in B], "i4"), px=[s["px"] for s in B], py=[s["py"] for s in B], cd=[s["cd"] for s in B], **{k: f4(k) for k in ("I", "V", "Z", "onda", "ancho")})

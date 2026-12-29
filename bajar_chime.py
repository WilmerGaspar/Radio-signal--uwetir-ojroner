"""Baja N estallidos al azar (semilla fija) del Catalogo 1 de CHIME/FRB y guarda solo la curva de luz.
Fuente: CANFAR, doi:10.11570/21.0007. Verifica el MD5 de cada archivo.
Uso: python bajar_chime.py [N]          N al azar, en curvas/
     python bajar_chime.py --multiples  los que tienen varios subpulsos segun el Catalogo 2, en curvas_multiples/"""
import re, sys, os, hashlib, tempfile, subprocess, numpy as np, h5py
from concurrent.futures import ProcessPoolExecutor, as_completed
BASE = "https://cadc-west-01.canfar.net/vault"
DIR = "AstroDataCitationDOI/CISTI.CANFAR/21.0007/data/waterfalls/data"
OUT = "curvas"; SEED = 2026

def curl(url, dst):
    subprocess.run(["curl", "-sSfL", "--retry", "3", "-m", "300", "-o", dst, url], check=True)

def light_curve(c):
    """Normaliza cada canal por su ruido (medido FUERA del estallido) y suma todos por igual.
    Cambio hecho tras la primera corrida: el peso 1/ruido^2 fallaba en los archivos de
    2018-12-14 a 2019-01-04, donde pocos canales mal calibrados dominaban la suma."""
    c = c[~(np.isnan(c).any(1) | (c == 0).all(1))]
    m = np.median(c, axis=1, keepdims=True); mad = np.median(abs(c - m), axis=1, keepdims=True)
    c = c[mad[:, 0] > 0]
    pk = int(light_peak(((c - np.median(c, 1, keepdims=True)) / mad[mad[:, 0] > 0]).mean(0)))
    off = np.r_[0:max(0, pk - 20), min(c.shape[1], pk + 40):c.shape[1]]
    mu, sd = c[:, off].mean(1, keepdims=True), c[:, off].std(1)
    x = ((c - mu)[sd > 0] / sd[sd > 0, None]).sum(0)
    return (x - x[off].mean()) / x[off].std(), pk, len(c)

def light_peak(x, w=4):
    return np.convolve(x, np.ones(w), "same").argmax()

def one(a):
    name, md5 = a
    fd, tmp = tempfile.mkstemp(suffix=".h5"); os.close(fd)
    try:
        curl(f"{BASE}/files/{DIR}/{name}", tmp)
        h = hashlib.md5()
        with open(tmp, "rb") as f:
            for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
        if md5 and h.hexdigest() != md5: raise IOError("MD5 no coincide")
        with h5py.File(tmp, "r") as f:
            g = f["frb"]; x, pk, nch = light_curve(g["calibrated_wfall"][:])
            t = g["plot_time"][:]; dt = float(np.median(np.diff(t)))
            np.savez(f"{OUT}/{name.split('_')[0]}.npz", x=x, pico=pk, canales=nch, dt_ms=dt, n_recorte=len(t), dm=float(g.attrs["dm"]))
        return name, None
    except Exception as e:
        return name, repr(e)[:200]
    finally:
        os.remove(tmp)

if __name__ == "__main__":
    multi = "--multiples" in sys.argv
    if multi: OUT = "curvas_multiples"
    n = int(sys.argv[1]) if len(sys.argv) > 1 and not multi else 100
    os.makedirs(OUT, exist_ok=True); curl(f"{BASE}/nodes/{DIR}?limit=5000", "lista.xml")
    t = open("lista.xml").read(); L = []
    for a, b in re.findall(r"<vos:node\b([^>]*)>(.*?)(?=<vos:node\b|\Z)", t, flags=re.S):
        u = re.search(r'uri="[^"]*/([^/"]+\.h5)"', a); m = re.search(r"core#MD5\"[^>]*>(?:md5:)?([0-9a-f]{32})", b)
        if u: L.append((u.group(1), m and m.group(1)))
    L.sort(); pick = [L[i] for i in np.random.default_rng(SEED).permutation(len(L))[:n]]
    if multi:
        from comparar_catalogo import subpulsos
        S = subpulsos(); pick = [p for p in L if len(S.get(p[0].split("_")[0], [])) > 1]
    pick = [p for p in pick if not os.path.exists(f"{OUT}/{p[0].split('_')[0]}.npz")]
    print(len(L), "archivos;", sum(m is not None for _, m in L), "con MD5; por bajar", len(pick), flush=True)
    with ProcessPoolExecutor(6) as ex:
        for i, f in enumerate(as_completed([ex.submit(one, p) for p in pick]), 1):
            nm, err = f.result(); print(i, nm, err or "ok", flush=True)

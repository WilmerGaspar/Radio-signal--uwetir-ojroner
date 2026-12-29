"""Baja los estallidos de confirmacion y guarda la curva total y 8 bandas de 50 MHz (400 a 800 MHz)."""
import os, re, tempfile, hashlib, numpy as np, h5py
from concurrent.futures import ProcessPoolExecutor, as_completed
from bajar_chime import curl, light_curve, BASE, DIR
from comparar_catalogo import leer_catalogo
OUT = "curvas_bandas"; N_CONF = 100

def bandas(c, w, fr, pk):
    """Eje de frecuencia: w va de 800 a 400 MHz y plot_freq (fr) de 400 a 800. Se comprobo con peak_freq del catalogo oficial.
    c se compara con w para saber en que sentido viene y se deja en el orden de fr."""
    k = w.shape[1]; z = lambda a: np.nan_to_num((a - np.nanmean(a, 1, keepdims=True)) / (np.nanstd(a, 1, keepdims=True) + 1e-12))
    W, C = z(w), z(c); r = range(max(0, pk - k), min(c.shape[1] - k, pk) + 1)
    dire, inv = (max(float((Q[:, i:i + k] * W).mean()) for i in r) for Q in (C, C[::-1]))
    if dire > inv: c = c[::-1]
    off = np.r_[0:max(0, pk - 20), min(c.shape[1], pk + 40):c.shape[1]]; B, N = [], []
    for lo in range(400, 800, 50):
        q = c[(fr >= lo) & (fr < lo + 50)]; q = q[~(np.isnan(q).any(1) | (q == 0).all(1))]; N.append(len(q))
        if len(q) < 50: B.append(np.full(c.shape[1], np.nan)); continue
        q = q - q[:, off].mean(1, keepdims=True); sd = q[:, off].std(1); x = (q[sd > 0] / sd[sd > 0, None]).sum(0); B.append((x - x[off].mean()) / x[off].std())
    return np.array(B), N, dire, inv

def one(a):
    name, md5 = a; fd, tmp = tempfile.mkstemp(suffix=".h5"); os.close(fd)
    try:
        curl(f"{BASE}/files/{DIR}/{name}", tmp); h = hashlib.md5()
        with open(tmp, "rb") as f:
            for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
        if md5 and h.hexdigest() != md5: raise IOError("MD5 no coincide")
        with h5py.File(tmp, "r") as f:
            g = f["frb"]; c = g["calibrated_wfall"][:]; x, pk, nch = light_curve(c)
            B, N, dire, inv = bandas(c, g["wfall"][:], g["plot_freq"][:], pk)
            np.savez_compressed(f"{OUT}/{name.split('_')[0]}.npz", x=x, pico=pk, dt_ms=float(np.median(np.diff(g["plot_time"][:]))), bandas=B.astype("f4"), canales=N, calce=[dire, inv], dm=float(g.attrs["dm"]))
        return name, None
    except Exception as e: return name, repr(e)[:150]
    finally: os.remove(tmp)

def lista():
    """Los elegidos, en el orden al azar con que se bajan: (bytes, archivo, md5)."""
    S = leer_catalogo(); vistos = {f[:-4] for d in ("curvas", "curvas_multiples") for f in os.listdir(d)}
    quiero = {n for n, R in S.items() if R[0]["catalog1_flag"] == "1" and len(R) == 1 and R[0]["snr_fitb"] not in ("", "nan") and float(R[0]["snr_fitb"]) >= 20 and n not in vistos}
    if not os.path.exists("lista.xml"): curl(f"{BASE}/nodes/{DIR}?limit=5000", "lista.xml")
    L = []
    for a, b in re.findall(r"<vos:node\b([^>]*)>(.*?)(?=<vos:node\b|\Z)", open("lista.xml").read(), flags=re.S):
        u = re.search(r'uri="[^"]*/([^/"]+\.h5)"', a); m = re.search(r"core#MD5\"[^>]*>(?:md5:)?([0-9a-f]{32})", b); l = re.search(r'core#length"[^>]*>(\d+)', b)
        if u and u.group(1).split("_")[0] in quiero: L.append((int(l.group(1)), u.group(1), m and m.group(1)))
    np.random.default_rng(1).shuffle(L); return L

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); L = [q for q in lista()[:N_CONF] if not os.path.exists(f"{OUT}/{q[1].split('_')[0]}.npz")]; print(len(L), "por bajar", flush=True)
    with ProcessPoolExecutor(8) as ex:
        for i, f in enumerate(as_completed([ex.submit(one, (q[1], q[2])) for q in L]), 1): n, e = f.result(); print(i, n, e or "ok", flush=True)

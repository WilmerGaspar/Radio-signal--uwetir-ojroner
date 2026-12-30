"""La ley 2 en 220 estallidos del Catalogo 2 de CHIME (H5 a H7 en HIPOTESIS.md).
Uso: python ley2_grande.py --bajar    (unos 3 GB de trafico; guarda solo 8 bandas por estallido en bandas_cat2/)
     python ley2_grande.py --medir    (los dos metodos, los pulsos fabricados y el control: ley2_medidas.json)
Con --b, la segunda tanda (H8 a H10): los archivos terminan en _b."""
import json, os, subprocess, sys, tempfile, warnings, zlib, numpy as np
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from leyes import NU, ajustar_eco, eco_medido, fuerza, pico
from comparar_catalogo import leer_catalogo
from revision import C2, ajuste
OUT = "bandas_cat2"; TANDA = "b" if "--b" in sys.argv else ""; LISTA = open(f"lista_ley2{TANDA}.txt").read().split(); SUF = "_b" if TANDA else ""      # --b: segunda tanda (H8 a H10)

def bandas(ruta, eco400):
    """8 bandas de 50 MHz; cada canal normalizado con su ruido lejos del estallido (antes, y despues de 6 ecos)."""
    import h5py; warnings.filterwarnings("ignore")
    f = h5py.File(ruta); dt = float(f.attrs["res_time"]) * 1e3; d = f["data"][:].astype(float); d[~f["flag"][:]] = np.nan; fr = f["index_map/freqs"][:]; g = f["good_freq"][:] & (np.isfinite(d).mean(1) > .9)
    s = np.nansum(d[g], 0); p = pico(s); off = np.r_[0:max(0, p - 12), min(len(s), p + max(40, int(6 * eco400 / dt))):len(s)]
    sd = np.nanstd(d[:, off], 1); g &= np.isfinite(sd) & (sd > 0); q = np.nan_to_num((d - np.nanmean(d[:, off], 1, keepdims=True)) / np.where(g, sd, 1)[:, None]); B, nu, n = [], [], []
    for c in NU:
        k = g & (abs(fr - c) < 25); y = q[k].sum(0); y = y - y[off].mean(); s = y[off].std(); B.append(y / s if s > 0 else np.full(len(y), np.nan)); nu.append(fr[k].mean() if k.any() else c); n.append(int(k.sum()))
    return dict(B=np.array(B, "f4"), nu=np.array(nu), n=np.array(n), dt=dt, p=p, off=off.astype("i2"), eco400=eco400)

def bajar1(a):
    n, e = a; dst = f"{OUT}/{n}.npz"
    if os.path.exists(dst): return n, None
    fd, t = tempfile.mkstemp(suffix=".h5"); os.close(fd)
    try: subprocess.run(["curl", "-sSfL", "--retry", "4", "-m", "400", "-o", t, C2 % n], check=True, capture_output=True); np.savez_compressed(dst, **bandas(t, e)); return n, None
    except Exception as x: return n, (getattr(x, "stderr", b"") or repr(x).encode())[-160:].decode(errors="replace")
    finally: os.remove(t)

if __name__ == "__main__" and "--bajar" in sys.argv:
    os.makedirs(OUT, exist_ok=True); C = leer_catalogo(); T = [(n, float(C[n][0]["scat_time"]) * 1e3) for n in LISTA]
    with ProcessPoolExecutor(6) as X:
        for i, f in enumerate(as_completed([X.submit(bajar1, t) for t in T]), 1):
            n, e = f.result()
            if e or i % 20 == 0: print(i, n, e or "ok", flush=True)

def dos(B, nu, dt, e400):
    """Los dos metodos. El eco de partida es el oficial llevado a 600 MHz."""
    t = max(.3, e400 * (400.2 / 600) ** 4); a = ajustar_eco(B, dt, t); L = int(np.clip(4 * e400 / dt, 60, 400)); b = None
    for a0, f in ((-4, 1), (-1.5, .5)):
        try: q = ajuste(B, dt, a0, t * f, nu, L)
        except Exception: continue
        if q and (b is None or q["chi2"] < b["chi2"]): b = q
    return a, b

def fabricar(z, m, al, rng):
    """Pulso con la fuerza, el ancho y el eco de este estallido, exponente al, sobre su propio ruido (trozos del fondo, corridos al azar)."""
    B, dt, off = z["B"].astype(float), float(z["dt"]), z["off"]; n = B.shape[1]; R = np.zeros_like(B); j = np.arange(n); c = int(rng.integers(len(off))); t = j * dt
    for i in range(8):
        y = B[i][off]; R[i] = np.resize(np.roll(y, c), n) if np.isfinite(y).all() else 0.
        if not np.isfinite(B[i]).all(): R[i] = np.nan; continue
        M = eco_medido(t, dt, int(z["p"]) * dt - .5 * dt + rng.uniform(-.5, .5) * dt, m["ancho"], np.clip(m["tau600"] * (z["nu"][i] / 600) ** al, .02, 500)); u = slice(max(0, int(z["p"]) - 20), None)
        R[i] += max(0., (M[u] * B[i][u]).sum() / (M[u] ** 2).sum()) * M
    return R

def medir1(n):
    z = np.load(f"{OUT}/{n}.npz"); z = {k: z[k] for k in z.files}; dt, e4 = float(z["dt"]), float(z["eco400"]); rng = np.random.default_rng(zlib.crc32(n.encode())); s = lambda q: q and {k: (round(v, 4) if isinstance(v, float) else v) for k, v in q.items()}
    B = z["B"].astype(float); a, b = dos(B, z["nu"], dt, e4); r = dict(nombre=n, eco400=round(e4, 2), leyes=s(a), revision=s(b), fuerza=[round(fuerza(q, "intensidad"), 1) if np.isfinite(q).all() else 0 for q in B])
    if a and a["err"] <= 1:
        r["fabricado"] = {str(al): [[s(q) for q in dos(fabricar(z, a, al, rng), z["nu"], dt, e4)] for _ in range(2)] for al in (-4., -4.4)}
        o = rng.permutation(8); c = ajustar_eco(B[o], dt, max(.3, e4 * (400.2 / 600) ** 4)); r["revuelto"] = c and round(c["alfa"], 3)
    return r

if __name__ == "__main__" and "--medir" in sys.argv:
    L = [n for n in LISTA if os.path.exists(f"{OUT}/{n}.npz")]; print(len(L), "de", len(LISTA), flush=True); R = []
    with ProcessPoolExecutor(4) as X:
        for i, f in enumerate(as_completed([X.submit(medir1, n) for n in L]), 1):
            R.append(f.result())
            if i % 40 == 0: print(i, flush=True)
    json.dump(sorted(R, key=lambda q: q["nombre"]), open(f"ley2_medidas{SUF}.json", "w"), separators=(",", ":"))

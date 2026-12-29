"""Agente RAW: recibe una senal cruda, elige el montaje, mide, se controla a si mismo y decide.

Sin frameworks ni servicios de pago: el ciclo mirar -> elegir -> medir -> decidir -> explicar
esta escrito a mano y todo queda en una bitacora. Motor: motor_roseta.py

Uso:  python agente_raw.py senal.csv            (tambien .npy, .npz y .h5 de CHIME)
      python agente_raw.py --demo               (la senal de murcielago del motor)
"""
import argparse, json, os
from functools import lru_cache
import numpy as np
from scipy.signal import find_peaks, hilbert
from scipy.ndimage import gaussian_filter1d
from frb_takens import geo_order
from motor_roseta import evaluar_topologia_roseta, generar_senal_roseta

ALFA = 0.01            # falsas alarmas permitidas en total, por instrumento
N_PATRON = 400         # piezas patron (ruido puro) con las que se compara
CONTEO_MIN = {"intensidad": 15, "onda": 22}   # con menos fuerza que esto, el numero de picos no es de fiar
N_MIN, N_MAX = 64, 4096
R1_MAX = (0.35, 0.17)  # memoria del ruido (dos lecturas): si pasa las dos, "no confiable"

def montajes(n):
    """Ajustes fijados con 33 estallidos de CHIME (intensidad) y con el motor original (onda)."""
    return {
        "intensidad": dict(usar_hilbert=False, sigma_suave=2, distancia=8, step=1),
        "onda": dict(usar_hilbert=True, sigma_suave=max(2, n / 100), distancia=max(8, int(0.11 * n)), step=2 if n >= 500 else 1),
    }

# ---------- instrumentos ----------
def geometria(x, montaje):
    r = evaluar_topologia_roseta(np.linspace(0, 1, len(x)), x, **montajes(len(x))[montaje])
    r["rugosidad"] = r["picos_morse"] + r["beta_1"]     # picos + agujeros: el ruido tiene MAS
    return r

def fuerza(x, montaje):
    """Filtro clasico de caja: que tanto sobresale la senal. No depende de la escala."""
    y = np.abs(hilbert(x)) if montaje == "onda" else x
    y = y - np.median(y); s = 1.4826 * np.median(np.abs(y)) + 1e-12
    c = np.concatenate([[0.0], np.cumsum(y / s)])
    return max(float((c[w:] - c[:-w]).max() / np.sqrt(w)) for w in (1, 2, 3, 4, 6, 8, 12, 24, 48) if w < len(x) // 2)

@lru_cache(maxsize=None)
def patrones(n, montaje):
    """Mide N_PATRON senales de puro ruido del mismo largo: con esto se calibra cada medida."""
    rng = np.random.default_rng(n)
    R = [(geometria(z, montaje)["rugosidad"], fuerza(z, montaje)) for z in rng.standard_normal((N_PATRON, n))]
    return np.array([a for a, _ in R]), np.array([b for _, b in R])

def memoria_del_ruido(x):
    """Parecido entre medidas vecinas (ruido sano: cerca de 0). Dos lecturas que deben coincidir:
    1) fuera de lo que sobresale; 2) en los tramos mas quietos. Una senal que oscila engana a la
    primera y unos pulsos muy juntos a la segunda, pero solo el fondo con vibracion sube las dos."""
    y = x - np.median(x); s = 1.4826 * np.median(np.abs(y))
    fuera = ~(np.convolve(np.abs(y) > 3 * s, np.ones(13), "same") > 0); par = fuera[1:] & fuera[:-1]
    uno = float(np.corrcoef(y[1:][par], y[:-1][par])[0, 1]) if par.sum() >= 24 else 1.0
    m = max(24, len(x) // 20); V = np.lib.stride_tricks.sliding_window_view(x, m); var = V.var(1).copy(); B = []
    while len(B) < 4 and np.isfinite(var).any():            # hasta 4 ventanas quietas que no se pisan
        i = int(np.argmin(var)); B.append(V[i]); var[max(0, i - m + 1):i + m] = np.inf
    B = np.array(B); B = B - B.mean(1, keepdims=True)
    return uno, float((B[:, 1:] * B[:, :-1]).sum() / ((B ** 2).sum() + 1e-300))

def tiene_forma(x, montaje):
    """Control de revoltura: si al desordenar los puntos la figura de Takens queda igual,
    lo que hay es un pico suelto, no un pulso con forma. Devuelve la probabilidad de azar."""
    y = np.abs(hilbert(x)) if montaje == "onda" else x
    k = max(1, round(montajes(len(x))[montaje]["sigma_suave"] / 2))     # onda: junta puntos para que quepa el pulso
    y = y[:len(y) // k * k].reshape(-1, k).mean(1)
    if len(y) < 32: return 1.0
    c = int(np.argmax(gaussian_filter1d(y, 2))); i = min(max(0, c - 16), len(y) - 32); w = y[i:i + 32]
    rng = np.random.default_rng(0); g = geo_order(w)
    return (1 + sum(geo_order(rng.permutation(w)) >= g for _ in range(199))) / 200

# ---------- agente ----------
class AgenteRaw:
    def __init__(self): self.bitacora = []
    def nota(self, paso, texto, **datos): self.bitacora.append(dict(paso=paso, texto=texto, **datos))

    def mirar(self, x):
        x = np.asarray(x, float).ravel(); malos = ~np.isfinite(x)
        if malos.mean() > 0.05: return None, f"{malos.mean():.0%} de los puntos estan vacios"
        if malos.any(): x = np.interp(np.arange(len(x)), np.flatnonzero(~malos), x[~malos])
        if not N_MIN <= len(x) <= N_MAX: return None, f"trae {len(x)} puntos y trabajo con {N_MIN} a {N_MAX}"
        if np.median(np.abs(x - np.median(x))) == 0: return None, "mas de la mitad de los puntos son iguales (sensor pegado o recortado)"
        self.nota("mirar", f"{len(x)} puntos, {int(malos.sum())} vacios rellenados"); return x, None

    def elegir(self, x):
        d = x - np.median(x); asim = float(d.max() / -d.min())
        orden = ["intensidad", "onda"] if asim > 1.5 else ["onda", "intensidad"]
        self.nota("elegir", f"sube {asim:.1f} veces lo que baja: empiezo con montaje '{orden[0]}'", asimetria=asim); return orden

    def medir(self, x, montaje):
        g, f = geometria(x, montaje), fuerza(x, montaje); G, F = patrones(len(x), montaje)
        pg = (1 + int((G <= g["rugosidad"]).sum())) / (N_PATRON + 1); pf = (1 + int((F >= f).sum())) / (N_PATRON + 1)
        self.nota("medir", f"montaje '{montaje}': {g['picos_morse']} picos y {g['beta_1']} agujeros (ruido tipico: {np.median(G):.0f} entre los dos); fuerza {f:.1f} (ruido tipico: {np.median(F):.1f})",
                  montaje=montaje, p_geometria=pg, p_fuerza=pf)
        return dict(montaje=montaje, p_geometria=pg, p_fuerza=pf, fuerza=f, **g)

    def correr(self, x):
        self.bitacora = []; x, falla = self.mirar(x)
        if falla: return self.cerrar("NO CONFIABLE", falla)
        r1 = memoria_del_ruido(x); alfa = ALFA / 2; medidas = []     # /2: hay hasta dos intentos
        for montaje in self.elegir(x):
            m = self.medir(x, montaje); medidas.append(m)
            m["pasa"] = (m["p_geometria"] <= alfa) + (m["p_fuerza"] <= alfa)
            if m["pasa"] == 2: break
            self.nota("reintentar", f"con '{montaje}' pasan {m['pasa']} de 2 instrumentos" + ("; pruebo el otro montaje" if len(medidas) == 1 else ""))
        mejor = max(q["pasa"] for q in medidas)
        # el veredicto usa el mejor intento; los picos se cuentan con el montaje propio de la senal
        m = dict(medidas[0] if medidas[0]["pasa"] else max(medidas, key=lambda q: q["pasa"]), pasa=mejor)
        if r1[0] > R1_MAX[0] and r1[1] > R1_MAX[1] and m["pasa"]:
            return self.cerrar("NO CONFIABLE", f"el ruido tiene memoria ({r1[0]:.2f}): hay vibracion o deriva de fondo y mis patrones no valen", m)
        if m["pasa"] == 2:
            m["p_forma"] = tiene_forma(x, m["montaje"]); m["con_forma"] = m["p_forma"] <= 0.05
            m["conteo_seguro"] = m["fuerza"] >= CONTEO_MIN[m["montaje"]]
            self.nota("control", "al revolver los puntos la figura se deshace: el pulso tiene forma" if m["con_forma"] else "al revolver los puntos la figura no cambia")
            return self.cerrar("SENAL", f"los dos instrumentos coinciden; picos contados: {m['picos_morse']}" + ("" if m["conteo_seguro"] else " (conteo poco seguro, senal debil)") + ("" if m["con_forma"] else ". Ojo: es un pico suelto, puede ser un pulso muy corto o un chispazo del equipo"), m)
        if m["pasa"] == 1:
            cual = "la fuerza, no la roseta" if any(q["p_fuerza"] <= alfa for q in medidas) else "la roseta, no la fuerza"
            return self.cerrar("DUDOSA", f"solo la reconoce {cual}: hay que revisarla a mano", m)
        return self.cerrar("RUIDO", "ningun instrumento ve algo distinto del ruido", m)

    def cerrar(self, veredicto, motivo, m=None):
        self.nota("decidir", f"{veredicto}: {motivo}"); return dict(veredicto=veredicto, motivo=motivo, medida=m, bitacora=self.bitacora)

# ---------- entrada y dibujo ----------
def cargar(f):
    e = os.path.splitext(f)[1].lower()
    if e == ".npy": return np.load(f)
    if e == ".npz": return np.load(f)["x"]
    if e in (".h5", ".hdf5"):
        import h5py; from bajar_chime import light_curve
        with h5py.File(f, "r") as h: return light_curve(h["frb"]["calibrated_wfall"][:])[0]
    if e in (".csv", ".txt", ".dat"):
        d = np.genfromtxt(f, delimiter="," if e == ".csv" else None); d = d[~np.isnan(d).all(1)] if d.ndim == 2 else d[1:] if np.isnan(d[0]) else d
        return d[:, -1] if d.ndim == 2 else d       # si hay varias columnas, la ultima es la senal
    raise SystemExit(f"No se leer archivos {e}")

def dibujar(x, r, salida):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    x = np.asarray(x, float); m = r["medida"]; k = montajes(len(x))[m["montaje"]]
    y = np.abs(hilbert(x)) if k["usar_hilbert"] else x - np.median(x)
    e = gaussian_filter1d(y, k["sigma_suave"]); e = np.maximum(e, 0) / (e.max() + 1e-12); p, _ = find_peaks(e, height=.30, distance=k["distancia"])
    t = np.linspace(0, 1, len(x)); R = np.maximum(e - .12, 0); th = 2 * np.pi * t + .42 * np.tanh(np.gradient(R, t) / 6)
    INK, G2, GR, B, O = "#191919", "#666666", "#e4e4e4", "#257de0", "#f47230"; plt.rcParams.update({"font.size": 11, "text.color": INK, "xtick.color": G2, "ytick.color": G2, "axes.edgecolor": GR, "axes.labelcolor": G2})
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.2), width_ratios=[1.7, 1]); fig.subplots_adjust(left=.06, right=.98, top=.76, bottom=.12, wspace=.14)
    fig.text(.06, .925, f"Veredicto: {r['veredicto'].replace('SENAL', 'SEÑAL')}", fontsize=17, weight="bold"); fig.text(.06, .865, r["motivo"][0].upper() + r["motivo"][1:], color=G2, fontsize=11.5)
    a.plot(x, color=B, lw=1.2); a.plot(p, x.max() * 1.1 * np.ones(len(p)), "v", color=O, ms=9); a.set_title("Señal cruda (▼ = pico contado)", loc="left", weight="bold"); a.set_xlabel("número de medida"); a.grid(axis="y", color=GR); a.set_axisbelow(True)
    b.plot(R * np.cos(th), R * np.sin(th), color=B, lw=2); b.set_aspect("equal"); b.set_xlim(-1, 1); b.set_ylim(-1, 1); b.set_xticks([]); b.set_yticks([]); b.set_title("Roseta (cada pétalo = un pulso)", loc="left", weight="bold")
    for q in (a, b): q.spines[["top", "right"]].set_visible(False); q.tick_params(length=0)
    fig.savefig(salida, dpi=150); plt.close(fig)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("archivo", nargs="?"); ap.add_argument("--demo", action="store_true"); a = ap.parse_args()
    if a.demo:
        s, _ = generar_senal_roseta(np.linspace(0, 1, 1000)); x = s + np.random.default_rng(1).normal(0, np.sqrt((s ** 2).mean() / 10 ** .8), 1000); base = "demo_murcielago"
    elif a.archivo: x = cargar(a.archivo); base = os.path.splitext(os.path.basename(a.archivo))[0]
    else: ap.error("falta el archivo (o usa --demo)")
    r = AgenteRaw().correr(x)
    for b in r["bitacora"]: print(f"[{b['paso']}] {b['texto']}")
    json.dump(r, open(f"{base}_agente.json", "w"), indent=1, ensure_ascii=False)
    if r["medida"]: dibujar(x, r, f"{base}_agente.png"); print("dibujo:", f"{base}_agente.png")

"""Motor de la roseta (codigo de Wilmer Espinoza): Morse + roseta 2D + numeros de Betti.

Unico cambio al original: sigma_suave, distancia y usar_hilbert son ahora opciones.
Con los valores por defecto da exactamente lo mismo que el original."""
import numpy as np
from scipy.signal import hilbert, find_peaks
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import Delaunay
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


def generar_senal_roseta(t: np.ndarray):
    """Genera un pulso FM descendente tipo murciélago con 3 ecos (4 eventos)."""
    centros = [0.14, 0.39, 0.64, 0.88]
    amplitudes = [1.00, 0.78, 0.62, 0.48]
    senal = np.zeros_like(t)
    for t0, amp in zip(centros, amplitudes):
        dt = t - t0
        envolvente = np.exp(-0.5 * (dt / 0.032) ** 2)
        fase = 2 * np.pi * (42.0 * dt - 350.0 * (dt ** 2))
        senal += amp * envolvente * np.cos(fase)
    return senal, centros


def evaluar_topologia_roseta(
    t: np.ndarray,
    senal: np.ndarray,
    eps_eval: float = 0.065,
    step: int = 2,
    umbral_morse: float = 0.30,
    sigma_suave: float = 10,
    distancia: int = 110,
    usar_hilbert: bool = True,
):
    """
    Calcula puntos críticos de Morse, proyección en roseta 2D
    y números de Betti (beta_0, beta_1) vía Euler-Poincaré sobre Delaunay.
    """
    # 1. Envolvente analítica (Hilbert) + suavizado (Morse)
    # usar_hilbert=False: la senal YA es intensidad (curvas de CHIME), no una onda
    base = np.abs(hilbert(senal)) if usar_hilbert else senal - np.median(senal)
    env = gaussian_filter1d(base, sigma=sigma_suave)
    if not usar_hilbert:
        env = np.maximum(env, 0.0)
    env_norm = env / (np.max(env) + 1e-12)
    picos, _ = find_peaks(env_norm, height=umbral_morse, distance=distancia)

    # 2. Proyección geométrica en roseta (0-células)
    theta = 2 * np.pi * (t - t[0]) / (t[-1] - t[0])
    r = np.maximum(env_norm - 0.12, 0.0)
    theta_mod = theta + 0.42 * np.tanh(np.gradient(r, t) / 6.0)
    pts = np.column_stack([r * np.cos(theta_mod), r * np.sin(theta_mod)])[::step]

    # Jitter mínimo para evitar degeneración numérica en Delaunay
    pts = pts + np.random.default_rng(0).normal(0, 1e-6, pts.shape)
    V = len(pts)
    tris = Delaunay(pts).simplices

    # 3. Radios de activación Vietoris-Rips para 2-células y 1-células
    a = np.linalg.norm(pts[tris[:, 1]] - pts[tris[:, 0]], axis=1)
    b = np.linalg.norm(pts[tris[:, 2]] - pts[tris[:, 1]], axis=1)
    c = np.linalg.norm(pts[tris[:, 0]] - pts[tris[:, 2]], axis=1)
    tri_rad = 0.5 * np.maximum(np.maximum(a, b), c)

    edges = np.unique(
        np.sort(np.vstack([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [0, 2]]]), axis=1),
        axis=0,
    )
    edge_rad = 0.5 * np.linalg.norm(pts[edges[:, 0]] - pts[edges[:, 1]], axis=1)

    # 4. Conteo de Betti_0, Euler-Poincaré (chi) y Betti_1
    e_act = edges[edge_rad <= eps_eval]
    E = len(e_act)
    F = int(np.sum(tri_rad <= eps_eval))
    if E > 0:
        rows = np.concatenate([e_act[:, 0], e_act[:, 1]])
        cols = np.concatenate([e_act[:, 1], e_act[:, 0]])
        b0, _ = connected_components(
            csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(V, V)),
            directed=False,
        )
    else:
        b0 = V

    chi = V - E + F
    b1 = max(0, b0 - chi)
    return {"picos_morse": len(picos), "beta_0": int(b0), "beta_1": int(b1), "chi": int(chi)}


def barrido_sensibilidad_snr(snr_db_lista=(20, 16, 12, 8, 4, 0, -4, -8), n_trials=12, seed=42):
    """Evalúa la robustez del algoritmo frente a ruido gaussiano en múltiples niveles SNR."""
    t = np.linspace(0, 1, 1000)
    senal_limpia, _ = generar_senal_roseta(t)
    pot_senal = np.mean(senal_limpia ** 2)
    rng = np.random.default_rng(seed)

    reporte = []
    for snr_db in snr_db_lista:
        sigma_ruido = np.sqrt(pot_senal / (10 ** (snr_db / 10.0)))
        exitos_morse, b1_senal, b1_ruido = 0, [], []

        for _ in range(n_trials):
            ruido = rng.normal(0, sigma_ruido, size=len(t))
            res_s = evaluar_topologia_roseta(t, senal_limpia + ruido)
            res_r = evaluar_topologia_roseta(t, ruido)
            if res_s["picos_morse"] == 4:
                exitos_morse += 1
            b1_senal.append(res_s["beta_1"])
            b1_ruido.append(res_r["beta_1"])

        reporte.append({
            "snr_db": snr_db,
            "exito_morse_pct": 100.0 * exitos_morse / n_trials,
            "beta_1_senal_media": float(np.mean(b1_senal)),
            "beta_1_ruido_media": float(np.mean(b1_ruido)),
        })
    return reporte

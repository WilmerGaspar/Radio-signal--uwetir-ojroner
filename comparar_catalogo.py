"""Compara los picos que cuenta el agente con los subpulsos del Catalogo 2 oficial de CHIME/FRB."""
import csv, glob, json, collections, subprocess, os, numpy as np
from multiprocessing import Pool
from agente_raw import AgenteRaw
CAT = "chimefrbcat2.csv"
URL = "https://cadc-west-01.canfar.net/vault/files/AstroDataCitationDOI/CISTI.CANFAR/25.0066/data/table/chimefrbcat2.csv"
def job(f):
    r = AgenteRaw().correr(np.load(f)["x"]); m = r["medida"]; return os.path.basename(f)[:-4], r["veredicto"], m["picos_morse"], m["fuerza"], m["montaje"], len(np.load(f)["x"])
def leer_catalogo():
    if not os.path.exists(CAT): subprocess.run(["curl", "-sSfL", "-o", CAT, URL], check=True)
    sub = collections.defaultdict(list)
    for r in csv.DictReader(open(CAT)): sub[r["tns_name"]].append(r)
    return sub
def subpulsos():
    """Tiempo de llegada de cada subpulso, en ms desde el primero (solo Catalogo 1)."""
    S = {}
    for n, R in leer_catalogo().items():
        if R[0]["catalog1_flag"] == "1": t = sorted({r["sub_num"]: float(r["mjd_400"]) for r in R}.values()); S[n] = [(x - t[0]) * 86400e3 for x in t]
    return S
if __name__ == "__main__":
    sub = leer_catalogo()
    with Pool(4) as p: R = p.map(job, sorted(glob.glob("curvas/*.npz"), key=lambda f: -os.path.getsize(f)), chunksize=4)
    T = [dict(nombre=n, veredicto=v, agente=k, fuerza=round(f, 1), montaje=mo, puntos=L, catalogo=len({r["sub_num"] for r in sub[n]}), mjd=[r["mjd_400"] for r in sub[n]]) for n, v, k, f, mo, L in R]
    json.dump(T, open("comparacion_catalogo.json", "w"), indent=1)
    for lo, hi in ((0, 15), (15, 1e9)):
        q = [d for d in T if lo <= d["fuerza"] < hi]; tab = collections.Counter((min(d["catalogo"], 3), min(d["agente"], 5)) for d in q)
        print(f"fuerza {lo}-{hi}: {len(q)} estallidos, mismo conteo {np.mean([d['catalogo']==d['agente'] for d in q]):.0%}  {{(catalogo, agente): n}}", dict(sorted(tab.items())))
    for d in T:
        if d["catalogo"] > 1 or (d["agente"] > 1 and d["fuerza"] >= 15):
            t = np.array([float(z) for z in d["mjd"]]); print(d["nombre"], "agente", d["agente"], "catalogo", d["catalogo"], "fuerza", d["fuerza"], d["montaje"], "separacion oficial ms", ((np.sort(t) - t.min()) * 86400e3).round(1).tolist())

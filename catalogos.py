"""Hay algo de rayos X o gamma ya catalogado donde cayeron los dos estallidos que no siguen el -4?
Pregunta a los catalogos de HEASARC (NASA) por todo lo que hay a menos de 6 grados y anota lo mas cercano. Si un catalogo no contesta, se detiene: un vacio por falla no cuenta como "no hay nada".
Uso: python3 catalogos.py   (escribe catalogos.json)"""
import datetime, io, json, subprocess, numpy as np
from concurrent.futures import ThreadPoolExecutor
from astropy.io.votable import parse
from comparar_catalogo import leer_catalogo
CAT = dict(fermilpsc="Fermi/LAT 4FGL", fermi3fhl="Fermi/LAT 3FHL", swbat157m="Swift/BAT 157 meses", swift2sxps="Swift/XRT 2SXPS", xmmssc="XMM-Newton", rass2rxs="ROSAT 2RXS", chanmaster="Chandra, observaciones", numaster="NuSTAR, observaciones", xmmmaster="XMM-Newton, observaciones", atnfpulsar="Pulsares ATNF")

def cerca(a):
    t, n, r, d = a; k = 6 / np.cos(np.radians(d + 6)); q = f"SELECT name,ra,dec FROM {t} WHERE dec BETWEEN {d - 6} AND {d + 6} AND ra BETWEEN {r - k} AND {r + k}"
    for _ in range(3):
        s = subprocess.run(["curl", "-s", "-m", "60", "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync", "--data-urlencode", "REQUEST=doQuery", "--data-urlencode", "LANG=ADQL", "--data-urlencode", "QUERY=" + q], capture_output=True).stdout
        if b'value="OK"' in s: break
    else: raise SystemExit(f"{t} no contesto")
    x = parse(io.BytesIO(s), verify="ignore").get_first_table().array; A, D = np.radians(np.array(x["ra"], float)), np.radians(np.array(x["dec"], float)); u, v = np.radians(r), np.radians(d)
    g = np.degrees(np.arccos(np.clip(np.sin(v) * np.sin(D) + np.cos(v) * np.cos(D) * np.cos(u - A), -1, 1))); i = int(g.argmin()) if len(g) else None
    return n, CAT[t], dict(a_menos_de_6_grados=int((g < 6).sum()), mas_cercano=None if i is None else str(x["name"][i]).strip(), a_grados=None if i is None else round(float(g[i]), 2))

if __name__ == "__main__":
    C = leer_catalogo(); R = {n: dict(error_de_posicion_grados=[round(float(C[n][0][k]), 3) for k in ("ra_err", "dec_err")]) for n in ("FRB20210922E", "FRB20200401B")}
    with ThreadPoolExecutor(6) as X:
        for n, c, v in X.map(cerca, [(t, n, float(C[n][0]["ra"]), float(C[n][0]["dec"])) for n in R for t in CAT]): R[n][c] = v
    json.dump(dict(fecha=datetime.datetime.now(datetime.timezone.utc).date().isoformat(), **R), open("catalogos.json", "w"), indent=0, ensure_ascii=False); [print(n, k, v) for n in R for k, v in R[n].items()]

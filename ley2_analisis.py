"""H5 a H7 (HIPOTESIS.md): lee ley2_medidas.json y contesta (ley2_grande.json). El dibujo lo hace ley2_dibujo.py."""
import json, numpy as np
from scipy.stats import binom, spearmanr
from comparar_catalogo import leer_catalogo
from ley2_grande import LISTA, SUF
R = json.load(open(f"ley2_medidas{SUF}.json")); C = leer_catalogo(); med = np.median
def ic(v):
    v = np.sort(v); n = len(v); k = int(binom.ppf(.025, n, .5)); return [float(v[max(0, k - 1)]), float(v[min(n - 1, n - k)])]      # exacto, por orden
bien = lambda q: bool(q) and q["err"] <= 1
U = [r for r in R if bien(r["leyes"])]; a = np.array([r["leyes"]["alfa"] for r in U]); e = np.array([r["leyes"]["err"] for r in U]); D = [r for r in U if bien(r["revision"])]; b = np.array([r["revision"]["alfa"] for r in D])
FA = {al: [(p[0]["alfa"], p[0]["err"], *((p[1]["alfa"], p[1]["err"]) if bien(p[1]) else (np.nan, np.nan))) for r in U for p in r["fabricado"][al] if bien(p[0])] for al in ("-4.0", "-4.4")}; FA = {k: np.array(v) for k, v in FA.items()}
S = dict(lista=len(LISTA), bajados=len(R), con_4_bandas=sum(bool(r["leyes"]) for r in R), medidos=len(U), mediana=float(med(a)), ic95=ic(a), segundo=dict(n=len(b), mediana=float(med(b)), ic95=ic(b)))
S["fabricados"] = {k: dict(n=len(v), mediana=float(med(v[:, 0])), ic95=ic(v[:, 0]), segundo=float(np.nanmedian(v[:, 2])), segundo_ic95=ic(v[np.isfinite(v[:, 2]), 2])) for k, v in FA.items()}
S["revueltas"] = float(med([r["revuelto"] for r in U if r.get("revuelto") is not None]))
f = {k: (v[:, 0] - float(k)) / v[:, 1] for k, v in FA.items()}["-4.0"]; z = (a + 4) / e; anc = lambda q: float(1.4826 * med(abs(q - med(q)))); g = np.random.default_rng(0); n0 = np.array([anc(g.choice(f, len(z))) for _ in range(5000)]); k0 = np.array([(abs(g.choice(f, len(z))) > 3).sum() for _ in range(5000)])
S["reparto"] = dict(ancho_real=anc(z), ancho_fabricado=anc(f), p=float((1 + (n0 >= anc(z)).sum()) / 5001), fuera_de_3=int((abs(z) > 3).sum()), fuera_de_3_esperado=float(k0.mean()), p_fuera=float((1 + (k0 >= (abs(z) > 3).sum()).sum()) / 5001))
esc1, esc2 = max(1, f.std()), max(1, np.nanstd((FA["-4.0"][:, 2] + 4) / FA["-4.0"][:, 3])); S["error_por"] = [float(esc1), float(esc2)]
raro = lambda x1, e1, x2, e2: (abs(x1 + 4) > 4 * e1) & (abs(x2 + 4) > 4 * e2) & ((x1 + 4) * (x2 + 4) > 0)
S["raros"] = [dict(nombre=r["nombre"], leyes=[r["leyes"]["alfa"], r["leyes"]["err"]], revision=[r["revision"]["alfa"], r["revision"]["err"]], chi2=r["revision"]["chi2"], eco400=r["eco400"], tau600=[r["leyes"]["tau600"], r["revision"]["tau600"]], ancho=r["leyes"]["ancho"], fuerza=r["fuerza"], repetidor=C[r["nombre"]][0]["repeater_name"]) for r in D if raro(r["leyes"]["alfa"], r["leyes"]["err"] , r["revision"]["alfa"], r["revision"]["err"])]
S["raros_fabricados"] = int(np.nansum(raro(*FA["-4.0"].T))); S["fabricados_n"] = len(FA["-4.0"])
una = {}; [una.setdefault(C[r["nombre"]][0]["repeater_name"] or r["nombre"], r["leyes"]["alfa"]) for r in U]; S["una_por_fuente"] = [len(una), float(med(list(una.values())))]
S["por_error"] = {t: [int(m.sum()), float(med(a[m])), ic(a[m])] for t, m in (("menor de 0.2", e < .2), ("0.2 a 0.5", (e >= .2) & (e < .5)), ("0.5 a 1", e >= .5)) if m.sum() > 5}
q = spearmanr([r["eco400"] for r in U], [r["leyes"]["tau600"] for r in U]); S["eco_oficial"] = float(q[0]); json.dump(S, open(f"ley2_grande{SUF}.json", "w"), indent=1, ensure_ascii=False)
if __name__ == "__main__": print(json.dumps({k: v for k, v in S.items() if k != "raros"}, indent=0, ensure_ascii=False)); [print(json.dumps(r)) for r in S["raros"]]

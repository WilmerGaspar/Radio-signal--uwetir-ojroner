"""Contesta H8 a H10 y junta las dos tandas de la ley 2 (ley2_juntas.json)."""
import json, sys, numpy as np
from scipy.stats import binom, fisher_exact
sys.argv = sys.argv[:1]
def ic(v): v = np.sort(v); n = len(v); k = int(binom.ppf(.025, n, .5)); return [round(float(v[max(0, k - 1)]), 2), round(float(v[min(n - 1, n - k)]), 2)]
def lee(suf):
    M = {r["nombre"]: r for r in json.load(open(f"ley2_medidas{suf}.json"))}; T = [r for r in json.load(open(f"ley2_candidatos{suf}.json")) if r.get("libre")]; o = []
    for r in T:
        c = max(1, r["libre"]["chi"] / r["libre"]["n"]); d = {m: (r[m]["chi"] - r["libre"]["chi"]) / c for m in ("fijo", "ancho", "doble")}; l, v = M[r["nombre"]]["leyes"], M[r["nombre"]]["revision"]
        # clase: 0 cabe en -4 con un pulso; 1 no cabe, y dos pulsos ganan claro (mas de 25 por debajo del libre); 2 no cabe, y dos pulsos o el ancho lo arreglan sin ganar; 3 no se arregla
        o.append(dict(nombre=r["nombre"], bandas=r["bandas"], a1=l["alfa"], e1=l["err"], a2=v and v["alfa"], e2=v and v["err"], a3=r["libre"]["x"][4], e3=r["libre"]["err"] * c ** .5, **d, clase=0 if d["fijo"] <= 16 else 1 if d["doble"] < -25 else 2 if min(d["doble"], d["ancho"]) <= 9 else 3))
    F = [p[0]["alfa"] for r in M.values() if r["leyes"] and r["leyes"]["err"] <= 1 for p in r["fabricado"]["-4.0"] if p[0] and p[0]["err"] <= 1]; K = json.load(open(f"ley2_calibracion{suf}.json")); P = np.array([p for k in json.load(open(f"ley2_control{suf}.json")) for p in k["pruebas"]]).reshape(-1, 3)
    return o, F, K, P
def resume(o, F, K, P):
    a = np.array([r["a1"] for r in o]); b = np.array([r["a2"] for r in o if r["a2"] is not None and r["e2"] <= 1]); c = np.array([r["a3"] for r in o if r["e3"] <= 1]); k = [sum(r["clase"] == j for r in o) for j in range(4)]; q = P[:, 0] > 16; f1 = sum(x["fijo"][2] > 16 for x in K)
    return dict(n=len(o), mediana=round(float(np.median(a)), 2), ic95=ic(a), fabricados=[round(float(np.median(F)), 2), ic(np.array(F))], metodo2=[len(b), round(float(np.median(b)), 2), ic(b)], con_canal=[len(c), round(float(np.median(c)), 2), ic(c)], clases=k, rechazan=sum(k[1:]), rechazan_fabricados=[f1, sum(x["doble"][2] > 16 for x in K), len(K)],
        p_rechazos=float(fisher_exact([[sum(k[1:]), k[0]], [f1, len(K) - f1]], alternative="greater")[1]), se_arreglan=k[1] + k[2], control_raros_sencillos=dict(rechazan=int(q.sum()), se_arreglan=int(((P[:, 1:].min(1) <= 9) & q).sum()), dos_ganan_claro=int(((P[:, 2] < -25) & q).sum())), sin_arreglo=[(r["nombre"], round(r["a3"], 2), round(r["e3"], 2), round(min(r["doble"], r["ancho"]), 1)) for r in o if r["clase"] == 3])
if __name__ == "__main__":
    A, B = lee(""), lee("_b"); S = dict(primera=resume(*A), segunda=resume(*B), juntas=resume(A[0] + B[0], A[1] + B[1], A[2] + B[2], np.r_[A[3], B[3]])); L = [len(open(f"lista_ley2{x}.txt").read().split()) for x in ("", "b")]; S["primera"]["lista"], S["segunda"]["lista"], S["juntas"]["lista"] = *L, sum(L); json.dump(S, open("ley2_juntas.json", "w"), indent=1)
    for k, v in S.items(): print(k); [print("  ", x, y) for x, y in v.items()]
    with open("ley2_tabla.csv", "w") as f:
        f.write("name,batch,n_bands,alpha_m1,err_m1,alpha_m2,err_m2,alpha_m3,err_m3,dchi2_fixed_minus4,dchi2_varying_width,dchi2_two_components,class\n"); N = ("ok_minus4", "two_components_preferred", "ambiguous", "unexplained"); g = lambda v: "" if v is None else f"{v:.3f}"
        for t, o in ((1, A[0]), (2, B[0])):
            for r in o: f.write(",".join([r["nombre"], str(t), str(r["bandas"]), *[g(r[k]) for k in ("a1", "e1", "a2", "e2", "a3", "e3", "fijo", "ancho", "doble")], N[r["clase"]]]) + "\n")

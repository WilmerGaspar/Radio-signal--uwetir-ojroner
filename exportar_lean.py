"""Pasa las ventanas de los 70 estallidos a enteros EXACTOS (cada numero guardado es un entero dividido por 2^k) para que Lean los cuente."""
import json, os, numpy as np
from fractions import Fraction
from leyes import H, LAG, pico
T = [d for d in json.load(open("confirmacion.json"))["estallidos"] if d["fuerza"] >= 15]; W = []; C = []
for d in T:
    x = np.load(f"curvas_bandas/{d['nombre']}.npz")["x"]; pk = pico(x); assert pk - H >= 0 and pk + H < len(x)
    v = [Fraction(float(q)) for q in x[pk - H:pk + H + 1]]; e = max(q.denominator for q in v); w = [int(q * e) for q in v]; W.append((d["nombre"], w))
    s = sum((w[i + LAG] - w[i]) ** 3 for i in range(len(w) - LAG)); C.append(s); assert (s > 0) == (d["flecha"] > 0)
print("Python exacto: positivos", sum(s > 0 for s in C), "de", len(C))
with open("lean/Datos.lean", "w") as f:
    f.write("/- Hecho por exportar_lean.py. Ventanas de 61 puntos de los 70 estallidos, como enteros exactos. No editar a mano. -/\nset_option maxRecDepth 4000\nnamespace Datos\n\n")
    for n, w in W: f.write(f"def {n} : List Int := [" + ", ".join(map(str, w)) + "]\n")
    f.write("\ndef ventanas : List (List Int) := [" + ", ".join(n for n, _ in W) + "]\n\nend Datos\n")
print("lean/Datos.lean", os.path.getsize("lean/Datos.lean") // 1024, "KB; digitos por numero", max(len(str(abs(q))) for _, w in W for q in w))

/-
Lean cuenta la ley 1 con aritmética exacta, sin decimales redondeados.
El signo de la flecha es el signo de la suma de los cubos (lo demás del cociente es positivo).
-/
import Datos

/-- Suma de `(x(i+2) - x(i))^3` en una ventana. -/
def cubos : List Int → Int
  | a :: b :: c :: t => (c - a) ^ 3 + cubos (b :: c :: t)
  | _ => 0

/-- Cuántas ventanas tienen flecha positiva. -/
def positivas (v : List (List Int)) : Nat := (v.filter fun w => decide (0 < cubos w)).length

theorem son_70 : Datos.ventanas.length = 70 := by decide +kernel
theorem de_61_puntos : Datos.ventanas.all (fun w => w.length == 61) = true := by decide +kernel

/-- **Ley 1, contada por Lean:** 52 de los 70 estallidos suben de golpe y bajan despacio. -/
theorem ley_1 : positivas Datos.ventanas = 52 := by decide +kernel

/-- Al revés: 18, y ninguno queda en cero. -/
theorem ley_1_alreves : positivas (Datos.ventanas.map List.reverse) = 18 := by decide +kernel

#print axioms ley_1
#print axioms ley_1_alreves

/-
Demostraciones de la parte de álgebra de las tres leyes.
Valen para cualquier anillo conmutativo `R` (enteros, fracciones, reales...). Solo usan Lean 4, sin Mathlib.

Lo que NO se demuestra aquí: que los estallidos reales cumplan las leyes. Eso lo dicen los datos.
-/
open Lean.Grind

namespace Leyes
variable {R : Type} [CommRing R]

/-- Suma de `f 0 + f 1 + ... + f (n-1)`. -/
def suma (f : Nat → R) : Nat → R
  | 0 => 0
  | n + 1 => suma f n + f n

theorem suma_igual {f g : Nat → R} (n : Nat) (h : ∀ i, i < n → f i = g i) : suma f n = suma g n := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [suma]; rw [ih (fun i hi => h i (by omega)), h n (by omega)]

theorem suma_primero (f : Nat → R) (n : Nat) : suma f (n + 1) = f 0 + suma (fun i => f (i + 1)) n := by
  induction n with
  | zero => simp only [suma]; grind
  | succ n ih => rw [suma, ih]; simp only [suma]; grind

/-- Sumar de atrás para adelante da lo mismo. -/
theorem suma_alreves (f : Nat → R) (n : Nat) : suma (fun i => f (n - 1 - i)) n = suma f n := by
  induction n generalizing f with
  | zero => rfl
  | succ n ih =>
    rw [suma_primero f n, ← ih (fun i => f (i + 1))]
    simp only [suma]
    have h : suma (fun i => f (n + 1 - 1 - i)) n = suma (fun i => f (n - 1 - i + 1)) n :=
      suma_igual n (fun i hi => by congr 1; omega)
    have h0 : n + 1 - 1 - n = 0 := by omega
    rw [h, h0]; grind

theorem suma_menos (f : Nat → R) (n : Nat) : suma (fun i => -f i) n = -suma f n := by
  induction n with
  | zero => simp only [suma]; grind
  | succ n ih => simp only [suma]; rw [ih]; grind

theorem suma_parte (f : Nat → R) (m k : Nat) : suma f (m + k) = suma f m + suma (fun j => f (m + j)) k := by
  induction k with
  | zero => simp only [suma, Nat.add_zero]; grind
  | succ k ih => rw [← Nat.add_assoc]; simp only [suma]; rw [ih]; grind

/-! ## La flecha del tiempo -/

/-- Suma de los cubos de la distancia a la diagonal de Takens: `m` parejas (x i, x (i+k)). -/
def cubos (x : Nat → R) (k m : Nat) : R := suma (fun i => (x (i + k) - x i) ^ 3) m
/-- Suma de los cuadrados de la misma distancia. -/
def cuadrados (x : Nat → R) (k m : Nat) : R := suma (fun i => (x (i + k) - x i) ^ 2) m
/-- La flecha. `g` es la función que normaliza (en el programa, `g D = √m / D^(3/2)`); el resultado vale con cualquiera. -/
def flecha (g : R → R) (x : Nat → R) (k m : Nat) : R := cubos x k m * g (cuadrados x k m)
/-- La misma señal con el tiempo al revés (ventana de `m + k` puntos). -/
def alreves (x : Nat → R) (k m : Nat) : Nat → R := fun i => x (m + k - 1 - i)

theorem cubos_alreves (x : Nat → R) (k m : Nat) : cubos (alreves x k m) k m = -cubos x k m := by
  unfold cubos
  rw [← suma_menos, ← suma_alreves (fun i => -(x (i + k) - x i) ^ 3) m]
  apply suma_igual; intro i hi
  have h1 : m + k - 1 - (i + k) = m - 1 - i := by omega
  have h2 : m + k - 1 - i = m - 1 - i + k := by omega
  simp only [alreves, h1, h2]; grind

theorem cuadrados_alreves (x : Nat → R) (k m : Nat) : cuadrados (alreves x k m) k m = cuadrados x k m := by
  unfold cuadrados
  rw [← suma_alreves (fun i => (x (i + k) - x i) ^ 2) m]
  apply suma_igual; intro i hi
  have h1 : m + k - 1 - (i + k) = m - 1 - i := by omega
  have h2 : m + k - 1 - i = m - 1 - i + k := by omega
  simp only [alreves, h1, h2]; grind

/-- **Teorema 1.** Al pasar el tiempo al revés, la flecha cambia de signo exactamente. -/
theorem flecha_alreves (g : R → R) (x : Nat → R) (k m : Nat) : flecha g (alreves x k m) k m = -flecha g x k m := by
  unfold flecha; rw [cubos_alreves, cuadrados_alreves]; grind

/-- **Teorema 1b.** Un pulso parejo (igual al derecho y al revés) tiene flecha cero. -/
theorem flecha_parejo [NoNatZeroDivisors R] (g : R → R) (x : Nat → R) (k m : Nat)
    (h : ∀ i, i < m + k → alreves x k m i = x i) : flecha g x k m = 0 := by
  have h3 : cubos (alreves x k m) k m = cubos x k m :=
    suma_igual m (fun i hi => by rw [h (i + k) (by omega), h i (by omega)])
  have h4 := cubos_alreves x k m
  have h5 : cubos x k m = 0 := by grind
  unfold flecha; rw [h5]; grind

/-! ## La misma cuenta que en los púlsares -/

/-- Función de asimetría: el cuadrado de la señal contra la señal corrida, menos lo contrario. -/
def asimetria (x : Nat → R) (k m : Nat) : R := suma (fun i => x i ^ 2 * x (i + k) - x i * x (i + k) ^ 2) m
/-- Lo que sobra: solo los `k` últimos puntos y los `k` primeros de la ventana. -/
def bordes (x : Nat → R) (k m : Nat) : R := suma (fun j => x (m + j) ^ 3) k - suma (fun j => x j ^ 3) k

theorem corrimiento (f : Nat → R) (k m : Nat) :
    suma (fun i => f (i + k)) m - suma f m = suma (fun j => f (m + j)) k - suma f k := by
  have h1 := suma_parte f m k
  have h2 := suma_parte f k m
  have h3 : suma (fun j => f (k + j)) m = suma (fun i => f (i + k)) m := suma_igual m (fun i _ => by rw [Nat.add_comm])
  rw [Nat.add_comm k m, h3] at h2; grind

/-- **Teorema 2.** La flecha de la figura de Takens es 3 veces la función de asimetría, más los bordes. -/
theorem cubos_es_asimetria (x : Nat → R) (k m : Nat) : cubos x k m = 3 * asimetria x k m + bordes x k m := by
  have h : cubos x k m = 3 * asimetria x k m + (suma (fun i => x (i + k) ^ 3) m - suma (fun i => x i ^ 3) m) := by
    unfold cubos asimetria
    induction m with
    | zero => simp only [suma]; grind
    | succ m ih => simp only [suma]; rw [ih]; grind
  rw [h, corrimiento (fun i => x i ^ 3) k m]; rfl

/-! ## La cuenta de brillantes y débiles
Se supone: fuentes repartidas parejo (las que caben hasta la distancia `r` son `c * r^3`) y brillo que cae con el
cuadrado de la distancia (`L = S * r^2`). Puede haber muchas clases de fuente, cada una con su `c` y su alcance `r`. -/

/-- Cuántas se ven en total: suma de `c * r^3` sobre las clases `(c, r)`. -/
def cuenta : List (R × R) → R
  | [] => 0
  | (c, r) :: t => c * r ^ 3 + cuenta t

/-- Si el límite de brillo baja `q^2` veces, el alcance de cada clase crece `q` veces. -/
theorem alcance (L S S' r q : R) (h : L = S * r ^ 2) (hS : S = S' * q ^ 2) : L = S' * (q * r) ^ 2 := by grind

/-- **Teorema 3.** Con el alcance `q` veces mayor se ven `q^3` veces más, sea cual sea la mezcla de clases. -/
theorem cuenta_escala (q : R) (t : List (R × R)) : cuenta (t.map fun p => (p.1, q * p.2)) = q ^ 3 * cuenta t := by
  induction t with
  | nil => simp only [List.map, cuenta]; grind
  | cons p t ih => simp only [List.map, cuenta]; rw [ih]; grind

/-- **Teorema 3b.** `N^2 * S^3` no cambia. Eso es decir que `N` cae como `S^(-3/2)`. -/
theorem potencia_tres_medios (N N' S S' q : R) (hN : N' = q ^ 3 * N) (hS : S = S' * q ^ 2) :
    N' ^ 2 * S' ^ 3 = N ^ 2 * S ^ 3 := by subst hN hS; grind

/-! ## El eco es una recta
Un eco puro pierde siempre la misma parte en cada paso: `x (i+1) = q * x i`, con `q = e^(-dt/tau)`. -/

theorem eco_pasos (x : Nat → R) (q : R) (h : ∀ i, x (i + 1) = q * x i) (i k : Nat) : x (i + k) = q ^ k * x i := by
  induction k with
  | zero => simp only [Nat.add_zero]; grind
  | succ k ih => rw [← Nat.add_assoc, h, ih]; grind

/-- **Teorema 4.** Todos los puntos `(x i, x (i+k))` de un eco puro caen en la recta por el origen de pendiente `q^k`,
y esa pendiente es suma de alturas entre suma de anchos: `suma x(i+k) = q^k * suma x(i)`, con cualquier número de puntos. -/
theorem eco_recta (x : Nat → R) (q : R) (h : ∀ i, x (i + 1) = q * x i) (k m : Nat) :
    (∀ i, x (i + k) = q ^ k * x i) ∧ suma (fun i => x (i + k)) m = q ^ k * suma x m := by
  refine ⟨fun i => eco_pasos x q h i k, ?_⟩
  induction m with
  | zero => simp only [suma]; grind
  | succ m ih => simp only [suma]; rw [ih, eco_pasos x q h m k]; grind

end Leyes

#print axioms Leyes.flecha_alreves
#print axioms Leyes.flecha_parejo
#print axioms Leyes.cubos_es_asimetria
#print axioms Leyes.cuenta_escala
#print axioms Leyes.potencia_tres_medios
#print axioms Leyes.eco_recta

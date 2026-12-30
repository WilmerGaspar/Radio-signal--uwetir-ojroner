# Hipótesis escritas antes de bajar los datos de confirmación (29 dic 2026)

Exploración (datos ya vistos): en 37 estallidos de un pulso con fuerza >= 15, la flecha del tiempo es positiva en 30.

**Medida, congelada.** En la figura de Takens (medida de ahora, medida 2 puntos después), la distancia con signo a la diagonal es
d = x(t+2) - x(t). Flecha = suma(d^3) / suma(d^2)^1.5 * raiz(n), con 30 puntos a cada lado del pico.
Positiva: sube de golpe y baja despacio. Al invertir el tiempo cambia de signo.

**Datos nuevos.** Los estallidos del Catálogo 1 con un solo subpulso oficial, S/N oficial >= 20 y nunca bajados antes (unos 212).
Se analizan los que tengan fuerza >= 15.

- **H1 (principal).** Más de la mitad tiene flecha positiva (prueba binomial, una cola, 1%).
- **H2.** La flecha crece con el tiempo de eco oficial (Spearman > 0, una cola, 1%).
- **H3.** El eco se alarga hacia las frecuencias bajas como una potencia de la frecuencia, con exponente cercano a -4
  (teoría de dispersión en plasma: -4 a -4.4). El catálogo oficial supone -4; aquí se deja libre.
  Estallidos con eco oficial >= 2 ms; 8 bandas de 50 MHz; mediana de los exponentes con su intervalo.

**Controles.** Curva invertida en el tiempo, ruido solo y pulsos simétricos simulados: deben dar mitad y mitad.

**Ajuste de tamaño (con 15 archivos bajados y ninguno analizado).** El servidor va lento: se usan los primeros 100 del orden al azar, sin mirar resultados antes.

**Corrección del eje (antes de mirar ningún resultado).** Las bandas salían con las frecuencias al revés. Se descubrió comparando con la
frecuencia del pico (`peak_freq`) del catálogo oficial, y se corrigió en el programa y en los 27 archivos ya bajados.

## H4: la recta del eco (escrita después de H1-H3, antes de medirla en los estallidos nuevos)
Un eco puro baja como e^(-t/tau). En la figura de Takens eso es una **recta que pasa por el origen**, con pendiente e^(-2 dt/tau):
el ángulo de la recta dice cuánto dura el eco. Exploración en 16 estallidos ya vistos (`curvas/`): rho 0.81 con el eco oficial.

**Medida congelada.** Pendiente = suma x(t+2) / suma x(t) en los 15 puntos que siguen al pico (es la recta del origen al centro de los puntos de bajada).
tau geométrico = -2 dt / ln(pendiente). Datos: los estallidos de `curvas_bandas/` con fuerza >= 15 y eco oficial >= 2 ms, donde esta medida no se ha hecho.

- **H4.** El tau geométrico crece con el eco oficial: Spearman > 0.6, y distinto de cero al 1%.
- Se espera que los ecos cortos salgan de más, porque el pulso tiene su propio ancho.

## H5 a H7: la ley 2 en grande (30 dic 2026, escrito antes de bajar los datos)
Pop y otros (arXiv:2610.34848) midieron el exponente del eco en un estallido y proponen hacerlo en más, porque los catálogos de CHIME lo fijan en -4.

**Datos.** `lista_ley2.txt`, 220 estallidos del Catálogo 2: un solo subpulso, S/N oficial >= 30, eco oficial >= 2 ms a 400 MHz, sin marca de excluido.
Quedan fuera los de H1-H4 y FRB20210415C, que ya se midió como pieza patrón. La lista queda congelada.

**Medida.** Las mismas 8 bandas de 50 MHz. Método 1, el principal: `ajustar_eco` de `leyes.py`, sin tocarlo. Método 2: `ajuste` de `revision.py`,
con la ventana alargada para ecos largos y la frecuencia media de los canales que sí se usaron en cada banda. Cuentan los que tengan 4 bandas útiles o más y error de 1 o menos.
No se cambia ninguna regla después de ver los exponentes; si algo falla, se dice.

**Calibración.** Para cada estallido se fabrican pulsos con su misma fuerza, ancho, eco y ruido real, con exponente -4 y con -4.4 (plasma turbulento). Se miden igual.
Eso dice qué marcaría la regla en cada caso, con sus propios defectos.

- **H5 (principal).** La mediana de los exponentes coincide con la de los pulsos fabricados con -4: el intervalo del 95% de la mediana (por orden, exacto) la contiene.
  Aparte se informa si distingue -4 de -4.4.
- **H6.** Los exponentes se reparten más de lo que explica el error: la dispersión real supera a la de los fabricados (1%).
- **H7.** Se listan los que se apartan de -4 más de 4 errores en los dos métodos. Son candidatos a no ser eco de plasma, no descubrimientos. Se compara con cuántos salen en los fabricados.
- **Control.** Con las frecuencias revueltas, la mediana debe quedar cerca de 0.

**Límite conocido.** CHIME escogió cuáles tienen eco suponiendo -4, así que la muestra puede estar cargada hacia ese valor.

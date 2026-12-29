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

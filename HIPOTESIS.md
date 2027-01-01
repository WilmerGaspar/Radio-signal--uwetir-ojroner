# Hipótesis escritas antes de bajar los datos de confirmación (29 dic 2026)

Exploración (datos ya vistos): en 37 estallidos de un pulso con fuerza >= 15, la flecha del tiempo es positiva en 30.

**Medida, congelada.** En la figura de Takens (medida de ahora, medida 2 puntos después), la distancia con signo a la diagonal es
d = x(t+2) - x(t). Flecha = suma(d^3) / suma(d^2)^1.5 * raíz(n), con 30 puntos a cada lado del pico.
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

## H8 a H10: segunda tanda, 230 estallidos más débiles (30 dic 2026, escrito antes de bajar los datos)
**Datos.** `lista_ley2b.txt`: las mismas condiciones de H5, pero con S/N oficial de 20 a 30. Quedan fuera todos los ya medidos (8 de los 238 ya se habían usado en H1-H4). La lista queda congelada.

**Medida.** Los mismos programas y los mismos cortes, sin tocarlos: `ley2_grande.py`, `ley2_analisis.py` y `ley2_candidatos.py`.
La prueba de los dos pulsos se inventó después de ver la primera tanda; aquí queda escrita de antemano, así que esta tanda sí sirve para confirmarla o tumbarla.
Rechaza -4: el ajuste con -4 fijo queda más de 16 por encima del libre. Se arregla: con dos pulsos, o con el ancho cambiante, queda a 9 o menos del libre.

- **H8.** La mediana (método 1, error de 1 o menos) coincide con la de los pulsos fabricados con -4: el intervalo del 95% la contiene.
- **H9.** Hay más rechazos de -4 que entre los fabricados de un solo pulso (Fisher, una cola, 1%), y al menos 8 de cada 10 rechazos se arreglan con dos pulsos o con el ancho cambiante.
- **H10.** Los que no se arreglan se listan como candidatos. En la primera tanda fueron 3 de 173. Por ser más débiles, aquí se esperan menos.
- **Control de H9 (en las dos tandas).** El ajuste de dos pulsos tiene más perillas y podría arreglar cualquier cosa. Por eso, a cada estallido que rechaza -4 se le fabrican
  pulsos **sencillos** con su exponente medido (raros de verdad) y se cuenta cuántas veces el de dos pulsos los "arregla". Si los arregla casi siempre, que un estallido se arregle no prueba que haya dos pulsos.
  La señal fuerte de dos pulsos es otra: que el de dos pulsos quede más de 25 por debajo del libre. También se cuenta en esos fabricados.

## Resultados de H5 a H10 (30 dic 2026)
- **H5: pasa, por poco.** Mediana -3.81 (-4.02 a -3.71); los fabricados dan -3.99. Los fabricados con -4.4 dan -4.41, fuera del intervalo.
- **H6: pasa.** Se reparten 2.75 veces el error, contra 0.88 en los fabricados (p = 0.0002).
- **H7:** 30 estallidos; en 333 fabricados, ninguno. Control con frecuencias revueltas: 0.08.
- **H8: no pasa, por un pelo.** Mediana -3.72 (-4.03 a -3.55); los fabricados dan -4.05.
- **H9: no pasa.** 6 rechazos de 93 contra 0 de 93, p = 0.014, y el límite era 0.01. De los 6 se arreglan 5, pero el control muestra que eso prueba poco: el ajuste de dos pulsos también arregla 11 de 17 pulsos raros sencillos (51 de 118 en la primera tanda).
  La señal fuerte de dos pulsos sale en 23 de 45 rechazos de la primera tanda y en 2 de 6 de la segunda; en los fabricados, en 0 de 135.
- **H10:** queda 1 de 93, FRB20220320B, en el límite (10.0 contra 9) y con la cola grave cortada por la ventana de los datos.
- **Control de la segunda tanda:** frecuencias revueltas, -0.26.
- **Defecto hallado en la segunda revisión (1 ene 2027):** el ajuste de dos pulsos de `ley2_candidatos.py` partía de pocos puntos y se quedaba corto en 31 de los 266 (χ² más de 0.5 por encima del mejor). Se le dieron más arranques y se repitió todo lo que depende de él. Las reglas y los cortes no se tocaron.
  - Cambia un solo estallido de grupo: FRB20220320B pasa de "no se arregla" a "en duda" (6.0 contra 9). Con eso H10 queda en 0 de 93, los grupos de los 266 en 215, 25, 23 y 3, y en H9 se arreglan 6 de 6.
  - El control de la segunda tanda queda en 12 de 17 (antes 11); el de la primera sigue en 51 de 118.
  - No cambian las medianas, los rechazos (45 y 6, contra 0 y 0), ni el resultado de H5 a H9.
  - Los otros ajustes se probaron con arranques distintos. El método 1 no se quedó corto en ninguno de los 266; el método 2, en uno (FRB20210115A, de -4.64 a -4.88), sin mover la mediana. En los 51 que no caben en -4, una búsqueda al azar con el programa ya corregido no cambió ningún grupo.

## H11 y una medida: ecolocalización (30 dic 2026)
Los datos ya estaban bajados y vistos, pero esta prueba no se había corrido. La regla se guarda aquí antes de hacerlo.

**H11. ¿El segundo pulso es una copia del primero?** Un eco que rebota en algo, o una lente gravitacional, repite el mismo pulso más tarde: la proporción entre los dos es la misma en todas las frecuencias.
Se prueba en los 25 estallidos donde dos pulsos ganan claro. Se compara el ajuste con proporción libre en cada banda contra el de una sola proporción para todas.
- **No es copia sencilla:** la diferencia de χ² (dividida por el χ² reducido del ajuste libre, si pasa de 1) supera el 99.9% de una χ² con (bandas - 1) grados. Por puro azar se espera menos de 1 en 25.
- **Compatible con copia:** no lo supera. Eso no prueba que lo sea: dos golpes parecidos del mismo objeto dan lo mismo.
- **Control:** copias fabricadas con ruido real, tres por estallido. Deben rechazarse cerca de 1 en 1000.
- **Límite:** el centelleo del gas puede cambiar los colores de cada imagen por separado, así que un rechazo descarta la copia sencilla, no todas.

**Medida del tamaño.** Se busca el salto más brusco de un punto al siguiente en la suma de las bandas. Cuenta si el salto, menos 3 veces su error, es al menos la mitad de la altura máxima.
Entre el principio de un punto y el final del siguiente pasan 2 puntos. En ese tiempo la luz recorre una distancia, y el motor que dio el golpe no puede ser mucho más grande que ella (Zhang 2023, sección IV.A).
Es una cota de orden de magnitud, no una medida de la forma.

### Resultados de H11 y del tamaño (30 dic 2026)
- **No es copia sencilla en 19 de 25.** Copias fabricadas rechazadas: 0 de 75.
  Cambio después de la primera corrida: el control rechazaba 2 de 75 porque el ajuste a veces se atoraba. Se agregaron 36 arranques, iguales para reales y fabricadas, cuando hay rechazo. Los reales siguieron en 19.
- **Compatibles con copia, 6:** FRB20200909B, FRB20210422B, FRB20210505B, FRB20220207A, FRB20221022F y FRB20230717C. Eso no prueba que lo sean.
- **Encendido rápido:** 62 de 450 estallidos con puntos de 0.983 ms (2 puntos: 589 km) y 1 más con puntos de 1.966 ms.
  Cambio después de ver los datos: se pide además que el salto se vea en 2 bandas o más, porque en FRB20230502A era una interferencia en una sola banda. Sin eso eran 112.

## H12. ¿Pueden tres golpes normales pegados hacerse pasar por un eco raro? (31 dic 2026)
Los datos de FRB20210922E y FRB20200401B ya se habían visto, y ya se sabía cómo ajustan tres pulsos con -4. Lo que no se ha corrido es esta prueba con golpes fabricados. La regla se guarda aquí antes de hacerlo (`triples.py`).

**Parte 1. Triples al azar.** Se fabrican golpes triples con eco normal (-4 exacto), con el brillo de cada banda, el ancho y el ruido real de cada uno de los dos estallidos. Se miden con el mismo calibrador que se usó en los 266 (un pulso libre, un pulso con -4, ancho variable, dos pulsos). Dos recetas, 200 golpes de cada una por estallido:
- *Medida:* las separaciones y los colores de los golpes 2 y 3 se sortean de los 25 estallidos dobles ya medidos (`forma.json`).
- *Amplia:* separaciones de 1 a 18 ms y alturas de 0.1 a 1 (parejas en logaritmo), con un color que cambia como la frecuencia elevada a un número entre -3 y 3.

"Tan raro como los reales" quiere decir: queda en la clase "no se explica", con exponente mayor que -2.5 y error de 0.3 o menos.
- **Casi nunca imitan:** 2% o menos en las dos recetas. **Imitan fácil:** 10% o más en alguna. **En medio:** a veces.
- **Control:** 100 golpes fabricados con el eco raro de verdad. Si el calibrador reconoce menos de la mitad, la parte 1 no sirve.

**Parte 2. Duelo.** Para cada estallido se comparan dos explicaciones: (T) tres pulsos con -4, en la versión que mejor ajusta al real, y (R) eco raro con el número de pulsos que ya se informó (uno en FRB20210922E, dos en FRB20200401B). La vara es D = (χ² de R - χ² de T) / χ² reducido de R. Un D alto favorece a los tres pulsos.
Se fabrican 120 golpes con cada explicación, se ajustan las dos a cada uno, y se mira dónde cae el D real.
- pT = parte de los fabricados con T que dan un D igual o menor que el real. pR = parte de los fabricados con R que dan un D igual o mayor. Las dos con (1 + cuenta) / 121.
- pT < 0.01 y pR ≥ 0.01: los tres pulsos con -4 quedan rechazados. pR < 0.01 y pT ≥ 0.01: queda rechazado el eco raro, y se corrige lo dicho. Las dos arriba: no se puede decidir. Las dos abajo: ninguna describe bien los datos.
- **Segundo duelo, solo en FRB20210922E:** lo mismo, con R de dos pulsos. Se informa aparte.

**Límite:** esto prueba tres pulsos que comparten eco y ancho propio. Más pulsos, o anchos distintos, quedan sin probar.

### Resultados de H12 (31 dic 2026)
- **Parte 1: casi nunca imitan.** 0 de 800 triples al azar salieron tan raros como los reales (0 de 200 en cada receta y estallido).
- **Control:** el calibrador reconoció 100 de 100 ecos raros fabricados en FRB20210922E y 93 de 100 en FRB20200401B.
- **Parte 2, FRB20200401B (eco raro con dos pulsos):** D real -41.1. Los fabricados con tres pulsos normales van de 29.3 a 107.3 y los de eco raro de -152.3 a -46.5. pT = 0.008 y pR = 0.008: **ninguna de las dos describe bien los datos.** El real queda mucho más cerca del eco raro.
- **Parte 2, FRB20210922E (eco raro con un pulso):** D real 29.3. Tres normales, de 30.7 a 102.0; eco raro, de -32.2 a 19.9. pT = 0.008 y pR = 0.008: **ninguna de las dos.** Queda entre los dos montones, pegado al borde de los tres normales.
- **Segundo duelo, FRB20210922E (eco raro con dos pulsos):** D real -14.5. Tres normales, de 4.1 a 57.7; eco raro, de -79.5 a -7.6. pT = 0.008 y pR = 0.017: **tres pulsos con -4, rechazados.** El eco raro pasa por poco.
- Con 120 fabricados, 0.008 es el valor más bajo posible: quiere decir que ninguno llegó.
- Los fabricados de la parte 2 salen de la versión que mejor ajusta. Otra versión de tres pulsos, que ajuste peor al real, no se probó por separado.
- El programa `triples.py` es el que se subió con la regla, sin cambios. Lo único que se rehízo después de ver los resultados es el dibujo.
- **Defecto hallado en la revisión (31 dic 2026):** en la parte 1, las dos recetas usaban las mismas semillas, porque la semilla se armaba con el largo del nombre y "medida" y "amplia" tienen 6 letras. Los sorteos no eran del todo independientes. Se repitió la receta amplia con semillas nuevas: 0 de 400 tan raros. El resultado no cambia.
- **Segundo defecto, hallado el 1 ene 2027:** la búsqueda del mejor ajuste partía de pocos puntos. Se agregaron arranques en `ley2_candidatos.py` (parte 1) y en `dos_raros.py` y `triples.py` (parte 2), y se repitieron las dos partes completas. Las reglas no se tocaron.
  - Parte 1: igual, 0 de 800; el control, 193 de 200.
  - Parte 2, primer duelo de cada estallido: igual. Los números de los dos estallidos reales tampoco cambian.
  - **Segundo duelo, FRB20210922E (eco raro con dos pulsos): cambia el veredicto.** Tres de los 120 fabricados con eco raro estaban mal ajustados, y uno de ellos era el único que llegaba al real (daba -7.6; bien ajustado da -29.1). Ahora los de eco raro van de -79.5 a -17.0 y el real sigue en -14.5: pR = 0.008 en vez de 0.017. Por la regla escrita antes, **ninguna de las dos describe bien los datos.** El margen es chico.
  - Los 14 fabricados más cercanos al real en cada duelo se buscaron otra vez desde 45 puntos al azar, y no se movieron.

# Agente RAW para señales de radio (FRB)

*Small open tool that takes a raw signal, checks it against pure noise with a topological "rosette" engine
(Morse peaks + Betti numbers) and a classical boxcar filter, controls itself, and gives a verdict.
Tested on real CHIME/FRB bursts. Documentation in Spanish.*

El agente recibe una señal cruda y sigue un ciclo escrito a mano, sin frameworks ni servicios de pago:

    mirar -> elegir montaje -> medir con dos instrumentos -> controlarse -> decidir -> explicar

![Ejemplo](ejemplos/demo_murcielago_agente.png)

## Tres leyes en los estallidos de radio
![Los estallidos de radio llegan con eco](tres_leyes.png)

Pregunta: ¿qué matemática siguen estas señales y qué dice de lo que pasa allá? Las leyes 1 y 2 se escribieron en [HIPOTESIS.md](HIPOTESIS.md)
**antes de bajar** los datos de confirmación (97 estallidos nuevos; 70 con señal suficiente).

| Ley | Resultado | Control |
|---|---|---|
| 1. Suben de golpe y bajan despacio (la figura de Takens se carga a un lado de la diagonal) | 52 de 70 (p = 0.00003) | al revés 18, solo ruido 34, pulsos simétricos 38, de 70 |
| 1b. Más eco oficial, más flecha | rho 0.31, p = 0.004 | |
| 2. El eco crece al bajar la frecuencia como una potencia de -4 | mediana -4.0 (95%: -4.2 a -3.5), 15 estallidos | frecuencias revueltas: 0.0 |
| 3. El número cae con el brillo como una potencia de -1.5 | -1.53 ± 0.08, 407 estallidos | no estaba escrita de antemano |

**Qué pasa allá:** un destello muy corto cruza nubes de plasma; las ondas que dan un rodeo llegan tarde y dejan un eco. Las fuentes llenan el espacio más o menos parejo.

**Lo que hay que saber:**
- Las leyes ya se conocían. La flecha es, por álgebra y salvo los bordes, la función de asimetría de Stinebring y Cordes (1981) para púlsares.
- La ley 2 solo se pudo medir en 15 de los 29 estallidos con eco; FRB20190228A se sale (-2.05 ± 0.29; con otro ajuste, -2.7 ± 0.6).
- En la ley 3 el corte de brillo (10 Jy ms) se escogió viendo los datos; con corte 5 sale -1.32. Las fluencias de CHIME son mínimos.
- Tres archivos de los 100 no traen la curva calibrada y quedaron fuera.

Repetirlo: `bajar_bandas.py` (baja), `confirmar.py` (prueba), `leyes.py` (medidor y su calibración), `pagina.py` (dibujos y página).

## La geometría del eco
![El eco dibuja una línea recta](recta_del_eco.png)

Un eco puro baja como e^(-t/tau). En la figura de Takens eso es una **recta que sale del origen**, y su ángulo dice cuánto dura el eco.
La regla se escribió antes (H4 en [HIPOTESIS.md](HIPOTESIS.md)) y se probó en 29 estallidos nuevos: el eco sacado del ángulo y el oficial
van en el mismo orden (rho 0.92; 95%: 0.80 a 0.97). Con la señal al revés, 0.46. Los ecos cortos salen de más, porque el pulso tiene su propio ancho.

![Setenta estallidos, setenta figuras](galeria_figuras.png)

![Recreación del destello](animacion_eco.gif)

El anillo de la izquierda es una **recreación calculada**, no una foto: supone una sola nube delgada y usa el eco medido de FRB20180817A con la ley de -4.
El tamaño en el cielo no se conoce y el grosor del anillo es de dibujo. La señal y la figura sí son los datos reales.

### Los dos pulsos de FRB20181104C
![Segundo pulso](segundo_pulso.png)

**Corrección:** una versión anterior lo presentaba como candidato nuevo. No lo es: CHIME ya decía en 2021 que este estallido tiene dos picos distintos ([Catálogo 1, sección 3.3](https://arxiv.org/abs/2106.04352)).
Lo encontramos mirando las figuras, sin saberlo. El segundo llega unos 3.5 ms después, con el 18% de la altura.
Lo que sí conviene avisar: la tabla del Catálogo 2 lo trae como un solo pulso, y la curva ajustada ahí deja sin explicar el segundo por 12 veces el ruido.

## La revisión (`revision.py`)
![La revisión](revision.png)

- **Pieza patrón:** FRB20210415C, medido por [Pop y otros (2026)](https://arxiv.org/abs/2610.34848): -3.95 ± 0.07 y -4.14 ± 0.08. Aquí: -4.00 ± 0.05 (`leyes.py`) y -4.04 ± 0.09 (`revision.py`).
- **Ley 2 con un ajuste escrito aparte:** mediana -3.8 (de -4.6 a -3.2) en los mismos 15 estallidos. FRB20190228A pasa de -2.05 ± 0.29 a -2.7 ± 0.6: puede ser cosa del ajuste.
- **Ley 1:** contada otra vez con otro código, 52 de 70. La distancia de 2 puntos estaba escrita de antemano; con 1 punto salen 44 y con 3 salen 58.
- **Fermi:** los ejes del satélite calculados aquí coinciden con los que publica la NASA para un destello del mismo día (GRB190425089) dentro de 0.02 grados.
- **Carbono:** el bulto de 3.3 a 3.4 micras sale en la galaxia y no en dos estrellas vecinas medidas igual.
- **Qué es nuevo:** ningún fenómeno. Lo útil para otros es la medida libre del exponente, porque los catálogos de CHIME lo fijan en -4 (abajo se hace en 173 más). Las subidas y bajadas de 536 estallidos de CHIME ya las midieron con otro método Jiang y otros (2025, doi:10.3847/1538-4357/adf4c7).

## La ley 2 en grande: 220 estallidos del Catálogo 2
![El eco en 173 estallidos más](ley2_grande.png)

Los catálogos de CHIME fijan el exponente del eco en -4. Aquí se deja libre. El plan (H5 a H7) y la lista se guardaron en [HIPOTESIS.md](HIPOTESIS.md) **antes de bajar los datos**.
De los 220, 173 dieron 4 bandas útiles y un error de 1 o menos.

| Lo que se escribió antes | Resultado |
|---|---|
| H5. La mediana coincide con la de pulsos fabricados con -4 | **Sí, justo:** -3.81 (95%: -4.02 a -3.71); los fabricados dan -3.99. El segundo método, -3.95 (-4.11 a -3.74). Los fabricados con -4.4 dan -4.41: queda descartado como valor típico |
| H6. Se reparten más de lo que explica el error | **Sí:** 3 veces más (p = 0.0002) |
| H7. Los que se apartan más de 4 errores en los dos métodos | 30 estallidos; en 333 fabricados, ninguno |
| Control: frecuencias revueltas | 0.08 |

**Después de ver los datos** (exploración, `ley2_candidatos.py`) se probó si algo más sencillo explica a los que se salen. Esa prueba corrige el ensanchamiento dentro de cada canal, que los dos métodos no tenían.
- 45 de 173 no caben en un pulso sencillo con -4. De esos, **42 caben si son dos pulsos pegados** (ese ajuste tiene más perillas libres, así que ayuda a cualquiera).
- Pulsos dobles fabricados con -4 exacto dan 28 rechazos de 173; los sencillos, 0. O sea que los pulsos escondidos bastan para la mayor parte del desorden.
- **Tres no se arreglan ni así:** FRB20200401B (-1.9 ± 0.1), FRB20210922E (-1.4 ± 0.2) y, en el límite, FRB20210113E (-2.6 ± 0.2). Son candidatos: su cola puede no ser eco de plasma, o esconder más de dos pulsos.
- Con el canal corregido la mediana baja a -3.65 (-3.81 a -3.44). En los 91 estallidos donde ese defecto casi no pesa da -3.80 (-3.99 a -3.59), y los otros dos métodos dan -3.77 y -3.85.

**Límites:** CHIME escogió cuáles tienen eco suponiendo -4, así que la muestra puede estar cargada hacia ese valor. En púlsares ya se conocen exponentes más bajos que 4, y se explican con nubes de forma alargada o de tamaño limitado ([LOFAR](https://arxiv.org/abs/1706.04205)).
Los puntos son de 1 ms: para ver si de verdad hay dos pulsos hacen falta datos más finos (los de banda base de CHIME). En una búsqueda corta no apareció otra medida libre del exponente en tantos estallidos. Nadie de fuera la ha revisado.

Repetirlo: `ley2_grande.py --bajar`, `ley2_grande.py --medir`, `ley2_analisis.py`, `ley2_candidatos.py`, `ley2_candidatos.py --calibrar`, `ley2_dibujo.py`.

## ¿De qué estaba hecho lo que dio el golpe?
Se buscó en archivos públicos con el estallido mejor ubicado de los 97: **FRB20190425A**. Su galaxia candidata es UGC 10667, a unos 450 millones de años luz
([Bhardwaj y otros](https://arxiv.org/abs/2310.10018), [Panther y otros](https://arxiv.org/abs/2212.00954)).

![Átomos de la galaxia](atomos_galaxia.png)

![Espectro y dirección](huella_galaxia.png)

- **Materiales de la galaxia:** hidrógeno, oxígeno, nitrógeno y azufre en el gas (SDSS-MaNGA); carbono en moléculas tipo hollín (SPHEREx, NASA); hierro, magnesio, calcio y sodio en las estrellas.
  Neón y helio son solo indicios. La isla del argón queda pegada al borde del campo y no cuenta. Con estos mapas salen 1.5 estrellas nuevas por año, igual que lo publicado (1.5 ± 0.5).
- **Dirección:** el centro de la posición de CHIME cae 35 segundos de arco al este del centro de la galaxia (unos 70 000 años luz), en la orilla o más afuera. En ese círculo SPHEREx no ve carbono.
- **Partículas en el camino:** la medida de dispersión, 128.2, son 4 × 10^20 electrones por cada centímetro cuadrado. Entre un 30 y un 40% es de la Vía Láctea.
- **Percolación:** se prenden las casillas de la más brillante a la más débil. El estallido cruza de 400 a 800 MHz con el 2.9% prendido; revuelto, hace falta el 58% (la teoría para puro ruido da 59.3%). El cuadro ya viene corregido por la dispersión; sin eso el estallido no cabría en él.
  La idea de detectar objetos así es de [Langovoy y Wittich](https://arxiv.org/abs/1102.4803).

![Percolación del estallido](percolacion_golpe.png)

- **Rayos gamma:** Fermi (NASA) tenía la dirección de frente y no registró nada (`fermi.json`). El límite aproximado es 2 × 10^47 erg si viene de esa galaxia: un destello gamma corto común apuntado hacia acá se habría visto; uno débil, no.
- **Luz visible:** Pan-STARRS miró 3.5 horas después y no vio brillo nuevo ([Smartt y otros](https://arxiv.org/abs/2309.11340)).
- **Onda gravitacional:** LIGO detectó GW190425 unas 2.5 horas antes. Se propuso que era lo mismo; análisis posteriores lo ven poco probable ([Magaña Hernandez y otros](https://arxiv.org/abs/2404.02496)).

**Lo que no se sabe:** esto dice de qué está hecha la galaxia, no el objeto. El estallido no trae una marca legible de átomos: en su espectro hay altibajos fuertes, pero el centelleo del gas del camino también los hace, y ninguna línea fuerte conocida cae en su banda a esa distancia.
La galaxia es candidata, no segura. El carbono a 3.3 y 3.4 micras no se puede separar con SPHEREx, y su brillo absoluto puede tener un error de 30% o más. La línea de hidrógeno de SPHEREx (3.3 sigmas) es un indicio; la de MaNGA es clara.
Hay dos horas publicadas para el estallido, con 77 segundos de diferencia; Fermi se revisó con las dos.

Repetirlo: `bajar_spherex.py`, `espectro.py`, `percolacion.py`, `atomos.py`, `fermi_gamma.py` y `dibujo_huella.py` (piden `astropy` y `photutils`).

## Lo que está demostrado en Lean 4 (`lean/`)
Lean 4.37.1, sin Mathlib y sin huecos (`sorry`). Valen para cualquier anillo conmutativo.

| Teorema | Dice |
|---|---|
| `flecha_alreves` | Al pasar el tiempo al revés, la flecha cambia de signo exactamente |
| `flecha_parejo` | Un pulso simétrico tiene flecha cero |
| `cubos_es_asimetria` | La flecha (sin normalizar) es 3 veces la función de asimetría de los púlsares, más los bordes |
| `cuenta_escala`, `potencia_tres_medios` | Con fuentes repartidas parejo, el número cae como el brillo a la -3/2 |
| `eco_recta` | Un eco puro cae en una recta por el origen, y su pendiente es suma de alturas entre suma de anchos |
| `ley_1` | Con enteros exactos, 52 de las 70 ventanas tienen flecha positiva |

Lean demuestra el álgebra y cuenta los datos guardados. **No** demuestra que la naturaleza cumpla las leyes: eso lo dicen las mediciones.
Revisarlo: `cd lean && lake build`. Los datos exactos los escribe `exportar_lean.py`.

## Uso
    pip install numpy scipy matplotlib h5py ripser
    python agente_raw.py --demo              # señal de murciélago del motor
    python agente_raw.py mi_senal.csv        # también .npy, .npz y .h5 de CHIME (64 a 4096 puntos)

Veredictos: **SENAL** (los dos instrumentos coinciden), **DUDOSA** (solo uno), **RUIDO** (ninguno),
**NO CONFIABLE** (datos malos o fondo con vibración). Todo queda en un `.json` con la bitácora y un dibujo.

## Examen (`examen_agente.py`)
| Prueba | Resultado |
|---|---|
| 66 estallidos reales no usados para ajustar | 95% SENAL, 5% DUDOSA, 0 perdidos |
| 445 ruidos sanos (145 reales de CHIME, 300 simulados) | 0 falsas señales, 2% DUDOSA |
| 300 ruidos con memoria (tipo vibración) | 0 falsas señales |
| Contar 1 a 4 pulsos simulados, S/N 15 o más | 100% |
| Contar pulsos simulados, S/N 8 | poco fiable (50 a 100%) |

## ¿Cuenta bien los pulsos? (`prueba_multiples.py`)
Los 41 estallidos del Catálogo 1 con varios subpulsos oficiales, contra 92 de un solo pulso. El agente no se ajustó con estos datos
(7 de los 41 ya habían salido en el sorteo de `curvas/`).

![Prueba con varios pulsos](prueba_multiples.png)

Donde el agente dice que su conteo es seguro:

| Pregunta | Resultado |
|---|---|
| ¿Ve que hay varios pulsos, si están a 8 puntos o más? | 10 de 11 |
| ¿Los cuenta exacto y cada uno en su sitio? | 6 de 11 |
| ¿Junta en uno los que están a menos de 8 puntos? | 11 de 12 |
| ¿Dice "varios" cuando hay uno solo? (error) | 2 de 36 |

Donde el agente avisa "conteo poco seguro", dice "varios" por error en 21 de 56: el aviso hay que respetarlo.

- Cambios después de ver los datos: 2 de los 41 archivos tienen puntos de 1.97 ms en vez de 0.983, así que la regla pasó de 8 ms a 8 puntos
  (con la original: 10 de 12 y 5 de 12), y se agregó la prueba de posición.
- **Corrección:** una versión anterior decía que el agente acertaba los 3 subpulsos de FRB20181119D. El número coincide, pero los picos no están donde dice el catálogo.
- Fallas típicas: pierde un pulso con menos del 30% de la altura del mayor (FRB20181226B) y parte en varios un pulso ancho y ruidoso (FRB20181119D).

## Límites
- El motor cuenta picos por encima del 30% del máximo. Eso depende también de la fuerza, así que los dos instrumentos no son independientes.
- Uno de cada tres estallidos reales es tan corto que no se distingue de un pico suelto. El agente lo avisa.
- El ruido se supone parejo. Con mucha vibración de fondo responde NO CONFIABLE.
- Las fallas halladas con las semillas 5, 2027 y 2028 se corrigieron. El examen de arriba usa la semilla 2029, después de esos cambios.

## Primera prueba: figuras de Takens (`analizar.py`)
Con 99 estallidos al azar (semilla 2026) y 5% de falsas alarmas:

| Método | Detecta (IC 95%) | Puntos revueltos |
|---|---|---|
| Filtro clásico (caja) | 100% | 100% |
| Figura alargada (`orden`) | 81% (72 a 88) | 7% |
| Tamaño del lazo (`lazo`, medida principal) | 36% (26 a 47) | 4% |

![Takens](resultado.png)

- CHIME encontró estos estallidos por su relación señal/ruido, así que la comparación favorece al filtro clásico. Ninguno fue detectado solo por la geometría.
- Cambio tras la primera corrida: la suma de canales con peso 1/ruido² fallaba en 9 archivos (2018-12-14 a 2019-01-04).
  Ahora cada canal se normaliza y pesa igual. Antes: clásico 91%, orden 67%, lazo 27% (97 estallidos).
- El sorteo fue de 100; FRB20190531B no trae la versión calibrada.

## Archivos
`motor_roseta.py` motor de Wilmer Espinoza · `agente_raw.py` agente · `frb_takens.py` medidas de Takens ·
`bajar_chime.py` baja datos reales (unos 7 GB de tráfico, guarda solo las curvas) · `curvas/` 99 curvas al azar · `curvas_multiples/` los 41 con varios subpulsos

Datos: CHIME/FRB Collaboration (2021), ApJS 257, 59, doi:10.11570/21.0007 · Catálogo 2 (2026), arXiv:2601.09399, doi:10.11570/25.0066

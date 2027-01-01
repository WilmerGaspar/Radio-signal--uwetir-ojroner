# Agente RAW para señales de radio (FRB)

**[English version: the scattering index of 266 CHIME bursts](README.en.md)**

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
van en el mismo orden (rho 0.92; 95%: 0.80 a 0.97). Con la señal al revés, 0.46. Los ecos cortos salen más largos de lo que son, porque el pulso tiene su propio ancho.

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
- **Ley 2 con un ajuste escrito aparte:** mediana -3.8 (de -4.6 a -3.2) en los mismos 15 estallidos. FRB20190228A pasa de -2.05 ± 0.29 a -2.7 ± 0.6. Un tercer ajuste vuelve a dar -2.0 ± 0.3, y con dos pulsos queda en el límite: sigue como candidato.
- **Ley 1:** contada otra vez con otro código, 52 de 70. La distancia de 2 puntos estaba escrita de antemano; con 1 punto salen 44 y con 3 salen 58.
- **Fermi:** los ejes del satélite calculados aquí coinciden con los que publica la NASA para un destello del mismo día (GRB190425089) dentro de 0.02 grados.
- **Carbono:** el bulto de 3.3 a 3.4 micras sale en la galaxia y no en dos estrellas vecinas medidas igual.
- **Qué es nuevo:** ningún fenómeno. Lo útil para otros es la medida libre del exponente, porque los catálogos de CHIME lo fijan en -4 (abajo se hace en 266 más). Las subidas y bajadas de 536 estallidos de CHIME ya las midieron con otro método Jiang y otros (2025, doi:10.3847/1538-4357/adf4c7).

## La ley 2 en grande: 450 estallidos del Catálogo 2
![El eco en 266 estallidos](ley2_grande.png)

Los catálogos de CHIME fijan el exponente del eco en -4. Aquí se deja libre. El plan (H5 a H10) y las dos listas se guardaron en [HIPOTESIS.md](HIPOTESIS.md) **antes de bajar cada tanda**.
Se cuenta un estallido como medido si tiene 4 bandas útiles o más y un error de 1 o menos.
El S/N es el de la detección (`bonsai_snr` en la tabla del Catálogo 2), no el del ajuste (`snr_fitb`). Quedan fuera los estallidos de las leyes 1, 2 y 4; once de los 450 sí habían salido en la primera prueba de figuras (`curvas/`), donde no se midió ningún exponente.

| | Primera tanda (S/N 30 o más) | Segunda tanda (S/N 20 a 30) | Juntas |
|---|---|---|---|
| En la lista | 220 | 230 | 450 |
| Medidos | 173 | 93 | 266 |
| Mediana (95%) | -3.81 (-4.02 a -3.71) | -3.72 (-4.03 a -3.55) | -3.80 (-3.99 a -3.69) |
| Lo mismo en pulsos fabricados con -4 | -3.99 | -4.05 | -3.99 |
| Segundo método | -3.95 (-4.11 a -3.74) | -3.78 (-4.06 a -3.44) | -3.90 (-4.03 a -3.67) |
| No caben en un pulso con -4 | 45 | 6 | 51 |
| Lo mismo en pulsos sencillos fabricados con -4 | 0 de 173 | 0 de 93 | 0 de 266 |

**Cómo salieron las pruebas escritas antes:**
- Primera tanda: la mediana coincide con la de los fabricados, por poco (H5, pasa). Los exponentes se reparten 3 veces más de lo que explica el error (H6, pasa).
- Segunda tanda: la mediana no alcanza a tocar la de los fabricados (H8, **no pasa, por un pelo**). Hubo 6 rechazos contra 0, p = 0.014, y el límite era 0.01 (H9, **no pasa**).
- Las dos juntas, visto después: el valor típico anda por -3.8, un poco menos empinado que -4, y está en el borde de lo que se puede afirmar. El -4.4 queda descartado como valor típico.

**Los 51 que no caben en un pulso con -4:**
- **25 se explican claramente mejor con dos pulsos pegados.** En 135 pulsos sencillos fabricados que tampoco cabían, eso no pasó nunca. El Catálogo 2 trae cada uno como un solo pulso.
- **23 quedan en duda.** El ajuste de dos pulsos los arregla, pero eso solo no prueba mucho: también arregla 63 de esos 135 fabricados.
- **3 no se explican** ni con dos pulsos ni con un ancho que cambie con la frecuencia. Dos son claros: FRB20210922E (-1.4 ± 0.2) y FRB20200401B (-1.9 ± 0.1). Uno está justo en el límite: FRB20210113E (-2.6 ± 0.2; 9.4 contra 9). Son candidatos, no descubrimientos.
- **Corrección del 1 de enero de 2027.** Antes decía 22 y 4. La búsqueda de dos pulsos partía de pocos puntos y se quedaba corta en 31 de los 266. Con más arranques, FRB20220320B (-6.3 ± 0.5) pasa de "no se explica" a "en duda"; ya estaba en el límite, y su cola grave no cabe en la ventana de los datos. Los otros 265 quedan en el mismo grupo, y las medianas no cambian.
- **Los dos claros, vistos de cerca** ([figura](two_bursts.png), en inglés; `dos_raros.py`). Esta prueba se pensó después de ver los datos.
  - El eco se midió banda por banda, sin suponer ninguna ley, y sigue creciendo menos de lo debido en los dos. La pieza patrón, FRB20210415C, da -4.03 ± 0.07 con el mismo programa, aunque sus dos bandas más agudas quedan por encima de esa recta.
  - **Medidos otra vez con un programa aparte** (`aparte.py`: archivo crudo, 16 bandas, la hora exacta de cada canal, otra cuenta para el pulso) sale lo mismo: -1.41 ± 0.13 en FRB20210922E, -1.84 ± 0.10 en FRB20200401B con dos pulsos y -4.02 ± 0.06 en la pieza patrón. Tres estallidos normales parecidos dan de -3.7 a -4.6.
  - FRB20200401B trae un segundo pulso más débil, unos 7 ms después del primero. El Catálogo 2 lista uno solo. Contándolo, el exponente queda en -1.86 ± 0.12.
  - **¿Y si son tres golpes normales pegados?** ([figura](triples.png); `triples.py`; la regla se escribió antes, H12 en [HIPOTESIS.md](HIPOTESIS.md).) De 800 triples fabricados al azar con -4, ninguno quedó "sin explicar". El calibrador sí reconoció 193 de 200 ecos raros fabricados.
    En el duelo contra los tres pulsos con -4 que mejor imitan a cada uno, ninguno de 120 fabricados se parece tanto a un eco raro como el real. En FRB20200401B queda lejos; en FRB20210922E, contando un solo pulso, queda apenas afuera (29.3 contra 30.7).
  - **Pero el eco raro sencillo tampoco lo describe todo.** Con el número de pulsos que se había informado, los dos reales también quedan fuera de los 120 fabricados con eco raro (p < 0.01). En FRB20210922E se probó también con dos pulsos separados 1.45 ms (el exponente casi no cambia: -1.46 ± 0.15), y queda afuera por poco: el real da -14.5 y el fabricado más cercano, -17.0. En los dos falta algo que no se sabe qué es: podría ser otro golpe, o un eco que no es una exponencial pura.
    *Corrección del 1 de enero de 2027:* antes decía que FRB20210922E pasaba esa última prueba por poco (p = 0.017). Eso dependía de un solo fabricado mal ajustado.
  - **Exponentes así de bajos ya se habían publicado en otros estallidos.** Con el telescopio ASKAP, entre 0.8 y 1.7 GHz, [Scott y otros (2025)](https://arxiv.org/abs/2505.17497) midieron libre el exponente en 36 estallidos (15 con buen ajuste). Dos de un solo pulso dan -1.45 ± 0.2 (FRB20200430A) y -2.10 ± 0.03 (FRB20220918A). Los dos de aquí no son los primeros; lo que falta saber es por qué pasa.
- Los dos valores más extremos de la tabla no son exponentes de verdad: FRB20181223A (-12, el tope del ajuste) y FRB20230825F (+3.5) son ajustes malos de un solo pulso, con apenas 4 bandas.

**Límites:**
- La prueba de los dos pulsos se pensó después de ver la primera tanda. La segunda, más débil, no la confirmó al nivel que se había fijado.
- CHIME escogió cuáles tienen eco suponiendo -4, así que la muestra puede estar cargada hacia ese valor.
- Los dos primeros métodos no toman en cuenta el ensanchamiento dentro de cada canal. Con él, la mediana de todos da -3.59 (-3.77 a -3.44).
- El primer método usa el centro nominal de cada banda (725 MHz, por ejemplo) y no el promedio de los canales que quedaron buenos (unos 715). Con la frecuencia real la mediana pasa de -3.80 a -3.82 (-4.00 a -3.69). La tabla se deja como estaba.
- A ese tercer ajuste le falta un detalle (`redondeo.py`): CHIME alinea cada canal redondeando al punto siguiente, y eso ensancha el pulso hasta 1 ms. Contándolo, la mediana da -3.67 y los grupos quedan en 218, 24, 21 y 3 (en vez de 215, 25, 23 y 3). Los 3 que no se explican son los mismos. La tabla se deja como estaba.
- Una nube gruesa hace una cola que no es exponencial pura, y eso también baja el exponente medido (lo comentan [Pop y otros](https://arxiv.org/abs/2610.34848)). En púlsares ya se conocen exponentes más bajos que 4 ([LOFAR](https://arxiv.org/abs/1706.04205)).
- Los puntos son de 1 ms. Para saber si de verdad hay dos pulsos hacen falta datos más finos (los de banda base de CHIME).
- Otros ya midieron libre el exponente en menos estallidos: 36 con ASKAP ([Scott y otros](https://arxiv.org/abs/2505.17497)) y 8 de una misma fuente con LOFAR, de -4.5 a -1.7 y con errores grandes ([Gopinath y otros](https://arxiv.org/abs/2305.06393)). En una búsqueda corta no apareció otra con tantos como aquí. Nadie de fuera ha revisado esta.

La tabla con los 266 está en [`ley2_tabla.csv`](ley2_tabla.csv). Repetirlo: `ley2_grande.py --bajar`, `ley2_grande.py --medir`, `ley2_analisis.py`, `ley2_candidatos.py` (y con `--calibrar` y `--control`); lo mismo con `--b` para la segunda tanda; al final `ley2_juntas.py` y `ley2_dibujo.py`.

## ¿Qué forma tiene lo que dio el golpe? (`forma.py`)
![Qué se puede saber de lo que dio el golpe](forma.png)

**La señal no muestra la forma.** Un murciélago sabe qué gritó y cuándo; aquí no se sabe ninguna de las dos cosas. Lo que sí se puede medir, con la regla escrita antes en [HIPOTESIS.md](HIPOTESIS.md) (H11):

- **El eco habla de la nube, no del objeto.** Todos los puntos de un elipsoide, con la fuente en un foco y la Tierra en el otro, dan el mismo retraso. Con un solo eco no se sabe cuál es.
  Por ejemplo, los 8.0 ms de FRB20210415C ([Pop y otros](https://arxiv.org/abs/2610.34848)) salen con una nube a 1 pársec de la fuente y un rodeo de 2.6 veces la distancia de la Tierra al Sol, o con una a 100 pársecs y un rodeo 10 veces más ancho (sin corregir la expansión del universo).
- **En 19 de los 25 estallidos dobles, el segundo golpe no es una copia sencilla del primero.** Un rebote o una lente gravitacional sencilla guardarían la misma proporción en todas las frecuencias, y ahí no se guarda. De 75 copias fabricadas no se rechazó ninguna.
  Los otros 6 son compatibles con una copia, pero dos golpes parecidos del mismo objeto darían lo mismo. El rechazo supone la forma de pulso usada aquí, y el centelleo del gas también puede cambiar los colores.
- **El motor mide unos 600 km o menos** en los 62 estallidos (de 450) donde la señal sube la mitad de su altura o más de un punto al siguiente, visto en dos bandas o más. Son menos de 2 ms, y en ese tiempo la luz recorre 589 km.
  El argumento es el de [Zhang (2023)](https://arxiv.org/abs/2212.03972), y es una cota de orden de magnitud. Ahí caben una estrella de neutrones o un agujero negro de estrella. Una enana blanca entera no cabe, pero un pedazo chico de ella sí.

**Esto no es nuevo.** Con datos más finos, otros ya llegaron a tamaños mucho menores en otros estallidos: [1.9 km](https://arxiv.org/abs/2312.14133) y [30 metros](https://arxiv.org/abs/2105.10987), sin contar efectos relativistas. La prueba de la copia la usan quienes [buscan lentes gravitacionales](https://arxiv.org/abs/2204.06014).
El caso más parecido con fuente conocida es el de un magnetar de nuestra galaxia, [SGR 1935+2154, en 2020](https://arxiv.org/abs/2005.10324). También dio dos golpes con colores muy distintos, separados por 28.9 ms. Es un parecido, no una prueba.

Repetirlo: `forma.py` y `forma_dibujo.py`.

## ¿Salieron juntas las notas? ¿Alguien más vio los dos golpes raros?
![Hora de llegada de cada nota y rayos gamma en ese instante](pistas.png)

Pistas sobre FRB20210922E y FRB20200401B, los dos que claramente no siguen el -4. Todo esto se pensó después de ver los datos: son pistas, no pruebas.

- **Las notas llegaron juntas, una vez quitado el atraso del viaje** (`tiempo.py`). Los electrones del camino atrasan más a las graves: la de 400 MHz llegó 17 segundos (FRB20200401B) y 25 segundos (FRB20210922E) después de lo que habría llegado sin ellos.
  En FRB20200401B, quitado eso, las ocho bandas coinciden con 0.013 ms de dispersión (cada una se mide con un error de 0.03 a 0.11 ms). En FRB20210922E la banda más aguda (778 MHz) se adelanta 0.25 ± 0.09 ms. Es dudoso: de 40 golpes fabricados con todo a la vez, 1 salió igual de disparejo, y de 20 estallidos normales, 2.
  Un atraso de la propia fuente que creciera igual que el de los electrones no se podría distinguir.
- **El segundo golpe de FRB20200401B llega unos 7 ms después** y tiene cerca del 10% de la altura del primero. **Corrección:** una versión anterior decía 7.38 ± 0.10 ms. Ese error solo contaba el ruido: usando la hora exacta de cada canal salen de 6.7 a 7.0 ms, según cómo se ajuste (`aparte.py`). Es compatible con una copia (misma proporción en todas las bandas, p = 0.11), pero dos golpes distintos y parecidos darían lo mismo. En ese tiempo la luz recorre de 2000 a 2200 km.
- **Si la fuente se mueve, un solo estallido no lo dice.** Haría falta que se repitiera, y ninguno de los dos se repite en el Catálogo 2.
- **Ningún satélite revisado vio un destello de rayos gamma en ese instante** (`satelites.py`). En escalas de 8 milésimas (Fermi), 64 (Swift) o 50 (INTEGRAL) hasta 8 segundos, nada pasa de 2 sigmas a la hora del golpe.
  - FRB20210922E: Fermi/GBM lo tenía a la vista, y Swift/BAT dentro de su campo, a 34 grados del centro. Swift tiene ruido propio en 15-25 keV en uno de sus cuatro cuadrantes; por eso se usan 50-350 keV y los otros tres cuadrantes. INTEGRAL no tiene datos a esa hora.
  - FRB20200401B: a Fermi se lo tapaba la Tierra y Swift apuntaba a otro lado. INTEGRAL/SPI-ACS, que ve casi todo el cielo, estaba midiendo, pero el golpe le llegó por detrás, donde es menos sensible.
- **Que no se viera no descarta un magnetar.** Si la proporción entre gamma y radio fuera la de [SGR 1935+2154 en 2020](https://arxiv.org/abs/2005.10324), el destello sería de unos 4 × 10^-11 erg/cm², del orden de mil veces menos de lo que Fermi alcanza a ver (límites aproximados para 1 segundo: 3 × 10^-8 en 8-50 keV y 1 × 10^-7 en 50-300 keV).
- **No hay nada de rayos X o gamma catalogado en esas posiciones** (`catalogos.py`). Lo más cercano queda a 0.5 grados o más, unas cuatro veces el error de CHIME. En el archivo de la NASA (HEASARC) no aparece ninguna observación de Chandra, XMM-Newton o NuSTAR apuntada ahí, así que falta mirar con un telescopio sensible.
- **Ondas gravitacionales:** LIGO y Virgo no estaban en temporada de observación en ninguna de las dos fechas ([una terminó el 27 de marzo de 2020](https://en.wikipedia.org/wiki/List_of_gravitational_wave_observations), [la siguiente empezó el 24 de mayo de 2023](https://www.ligo.caltech.edu/news/ligo20230524)).

Las horas son las del Catálogo 2 (UTC en CHIME, a frecuencia infinita): 2021-09-22 11:23:04.230 y 2020-04-01 01:31:38.869. Como control, la hora que da el catálogo para SGR 1935+2154 coincide con la publicada a 0.3 ms.

Repetirlo: `tiempo.py`, `satelites.py` (baja unos 180 MB de la NASA), `catalogos.py` y `pistas_dibujo.py`.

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

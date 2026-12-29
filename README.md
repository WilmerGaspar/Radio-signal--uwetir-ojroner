# Agente RAW para señales de radio (FRB)

*Small open tool that takes a raw signal, checks it against pure noise with a topological "rosette" engine
(Morse peaks + Betti numbers) and a classical boxcar filter, controls itself, and gives a verdict.
Tested on real CHIME/FRB bursts. Documentation in Spanish.*

El agente recibe una señal cruda y sigue un ciclo escrito a mano, sin frameworks ni servicios de pago:

    mirar -> elegir montaje -> medir con dos instrumentos -> controlarse -> decidir -> explicar

![Ejemplo](ejemplos/demo_murcielago_agente.png)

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

Comparado con el catálogo oficial (`comparar_catalogo.py`), en los 39 estallidos fuertes el conteo coincide en 36 (92%).
Ojo: 37 de esos 39 tienen un solo pulso, así que decir siempre "uno" acertaría 95%. Los 2 con varios subpulsos salieron bien
(FRB20181019A: 2 subpulsos a 63.7 ms; FRB20181119D: 3). Dos casos son pocos: el Catálogo 1 tiene 41 con varios subpulsos.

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
`bajar_chime.py` baja datos reales (unos 7 GB de tráfico, guarda solo las curvas) · `curvas/` 99 curvas ya listas

Datos: CHIME/FRB Collaboration (2021), ApJS 257, 59, doi:10.11570/21.0007 · Catálogo 2 (2026), arXiv:2601.09399, doi:10.11570/25.0066

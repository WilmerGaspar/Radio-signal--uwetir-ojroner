# Radio bursts arrive with an echo

*[Versión en español](README.md), with every test in more detail.*

An independent look at public CHIME/FRB data. The part that may be useful to others: **the scattering index measured freely, burst by burst, in 266 bursts of CHIME/FRB Catalog 2**, where the catalogue fixes it at −4.
Nobody outside this project has checked these results yet.

![The echo in 266 bursts](ley2_grande_en.png)

## What was measured
Each burst is split into eight frequency bands. The scattering time follows τ ∝ ν^α, and α is left free.
The sample is every Catalog 2 burst (repeaters included) with one listed component, a listed scattering time of at least 2 ms at 400 MHz, no exclusion flag and S/N ≥ 20, except the 97 bursts used for the first laws and the reference burst. S/N is the detection value (`bonsai_snr` in the catalogue table), not the one from the fit (`snr_fitb`). Eleven of the 450 had appeared in our first test of Takens plots, where no index was measured.
The lists, the cuts and the hypotheses were committed to this repository **before downloading each batch** ([HIPOTESIS.md](HIPOTESIS.md), in Spanish).

| | Batch 1 (S/N ≥ 30) | Batch 2 (S/N 20 to 30) | Both |
|---|---|---|---|
| Bursts in the list | 220 | 230 | 450 |
| Measured (at least 4 bands, error ≤ 1) | 173 | 93 | 266 |
| Median α (95% interval) | −3.81 (−4.02 to −3.71) | −3.72 (−4.03 to −3.55) | −3.80 (−3.99 to −3.69) |
| Same measurement on simulated bursts with α = −4 | −3.99 | −4.05 | −3.99 |
| Second, separately written fit | −3.95 (−4.11 to −3.74) | −3.78 (−4.06 to −3.44) | −3.90 (−4.03 to −3.67) |
| Reject α = −4 with a single pulse | 45 | 6 | 51 |
| The same, simulated single pulses with α = −4 | 0 of 173 | 0 of 93 | 0 of 266 |

**Reference check:** for FRB 20210415C, [Pop et al. (2026)](https://arxiv.org/abs/2610.34848) give −3.95 ± 0.07 and −4.14 ± 0.08. The two fits used here give −4.00 ± 0.05 and −4.04 ± 0.09.

## How the predictions did
- **Batch 1.** The median agreed with the simulated −4 bursts, narrowly (pass). The scatter is about three times larger than the errors allow (pass).
- **Batch 2.** The median just missed the simulated value, −4.05 (**fail, by a hair**). There were 6 rejections against 0 simulated, p = 0.014, short of the 1% level set in advance (**fail**).
- **Together, after the fact:** the typical index is about −3.8, slightly shallower than −4 and at the edge of significance. An index of −4.4 is ruled out as the typical value.

## The bursts that do not fit
Of the 51 bursts that reject −4 with a single pulse:
- **25 are clearly better described by two components** with α = −4 (Δχ² above 25 against a single pulse with free α). Two components have more free parameters, so this was checked on simulations: it never happened in 135 simulated single pulses with an unusual α that also rejected −4. Catalog 2 lists one component for each of them.
- **23 are ambiguous.** Two components do repair the fit, but that alone proves little: they also repair 63 of those 135 simulated pulses.
- **3 are not explained** by two components or by a width that changes with frequency:

| Burst | α (includes intra-channel smearing) | Comment |
|---|---|---|
| FRB 20210922E | −1.41 ± 0.16 | clear, detected in 8 bands |
| FRB 20200401B | −1.94 ± 0.12 | clear, detected in 8 bands |
| FRB 20210113E | −2.59 ± 0.20 | marginal (Δχ² of 9.4 against a limit of 9) |

**Correction (1 January 2027).** This list used to have four bursts. The two-component search started from too few points and missed the best fit in 31 of the 266 bursts. With more starting points, FRB 20220320B (−6.34 ± 0.49) moves from unexplained to ambiguous. It was already marginal, and its low-frequency tail does not fit in the data window. The other 265 bursts keep their class, and the medians do not change.

The two most extreme values in the table are not physical indices: FRB 20181223A (at the −12 limit of the fit) and FRB 20230825F (+3.5) are poor single-pulse fits in only 4 bands.

The three above are candidates, not discoveries. Their tails may not be plasma scattering, or they may hide more components.

### A closer look at the two clear ones
![Two bursts, band by band](two_bursts.png)

This check was designed after seeing the data (`dos_raros.py`, numbers in `dos_raros.json`). Component heights are free in each band and cannot be negative.

- **The shallow index does not depend on the power-law fit.** With the tail measured separately in each band, the points still fall on a shallow line in both bursts. The reference burst FRB 20210415C, fitted with the same code, gives −4.03 ± 0.07, although its two highest bands lie above that line.
- **A separately written measurement agrees** (`aparte.py`: raw file, 16 bands, exact time of each channel, numerical pulse template): −1.41 ± 0.13 for FRB 20210922E, −1.84 ± 0.10 for FRB 20200401B with two components, and −4.02 ± 0.06 for the reference burst. Three similar ordinary bursts give −3.7 to −4.6.
- **FRB 20200401B has a second, weaker component about 7 ms after the first** (χ² falls from 703.5 to 533.9 with 9 more parameters). Catalog 2 lists one. With it, α = −1.86 ± 0.12.
- **Shallow indices have been reported before in other bursts.** With ASKAP, between 0.8 and 1.7 GHz, [Scott et al. (2025)](https://arxiv.org/abs/2505.17497) left the index free in 36 bursts (15 with good fits). Two of their single-component bursts give −1.45 ± 0.2 (FRB 20200430A) and −2.10 ± 0.03 (FRB 20220918A). The two bursts here are not the first of their kind.
- **Three components with α = −4 do not explain them, at least when they share width and tail** (`triples.py`; the rule was written before running it, H12 in [HIPOTESIS.md](HIPOTESIS.md)). None of 800 random simulated triples ends up in the unexplained class, while 193 of 200 simulated shallow bursts do.
  Against the best-fitting three components at −4, none of 120 simulated bursts favours a free index as strongly as the data (p < 0.01 in each comparison). The margin is wide for FRB 20200401B and thin for FRB 20210922E when one pulse is assumed (D = 29.3, lowest simulated value 30.7).
- **A simple shallow index is not a complete description either.** With the number of components reported above, both bursts also fall outside the 120 simulated shallow bursts (p < 0.01). FRB 20210922E was also tested with two components 1.45 ms apart and α = −1.46 ± 0.15; it falls just outside (D = −14.5, closest simulated value −17.0). In both bursts something is still missing, perhaps another component or a tail that is not a pure exponential.
  *Correction (1 January 2027):* this page used to say that FRB 20210922E passed that last test marginally (p = 0.017). That depended on a single simulated burst whose fit had stopped short of the best solution.

![Three ordinary components against a shallow index](triples_en.png)

More than three components, or components with different widths, were not tested. Baseband data would show what is missing.

## What can be said about the source
![What can be said about the source](forma_en.png)

**The signal does not show its shape.** The rule for the first test was written down before running it ([HIPOTESIS.md](HIPOTESIS.md), H11).

- **The echo speaks of the cloud, not of the source.** Every point of an ellipsoid with the source and the Earth at its foci gives the same delay, so one echo cannot locate the cloud.
- **In 19 of the 25 two-component bursts, the second pulse is not a simple copy of the first.** A simple reflection or a simple gravitational lens would keep the same flux ratio in every band. None of 75 simulated copies was rejected. The other 6 are compatible with a copy, which does not show that they are copies. The test assumes the pulse shape used here, and scintillation can also change the ratio.
- **The engine is about 600 km or smaller** in the 62 bursts (of 450) that rise by at least half of their peak from one sample to the next, seen in at least two bands. That takes under 2 ms, and light travels 589 km in that time. This is the order-of-magnitude argument reviewed by [Zhang (2023)](https://arxiv.org/abs/2212.03972). A neutron star or a stellar-mass black hole fits. A whole white dwarf does not, although a small patch of one would.

None of this is new physics. With finer data, others have reached much smaller sizes in other bursts, [1.9 km](https://arxiv.org/abs/2312.14133) and [30 m](https://arxiv.org/abs/2105.10987), neglecting relativistic effects.
The Galactic magnetar [SGR 1935+2154](https://arxiv.org/abs/2005.10324) also gave two pulses with very different spectra in 2020, 28.9 ms apart. That is a similarity, not evidence.

## Did all the notes leave together? Did anyone else see the bursts?
![Arrival time of each band, and gamma rays at the same instant](pistas_en.png)

Clues about FRB 20210922E and FRB 20200401B, the two bursts that clearly depart from −4. All of this was designed after seeing the data.

- **Once a ν⁻² delay is removed, the bands arrive together** (`tiempo.py`). In FRB 20200401B the eight bands agree with a weighted rms of 0.013 ms, with errors of 0.03 to 0.11 ms per band (ΔDM = +0.028 ± 0.003 from the catalogue value).
  In FRB 20210922E (ΔDM = +0.080 ± 0.008) the 778 MHz band is early by 0.25 ± 0.09 ms. This is marginal: χ² = 19.3 for 6 degrees of freedom, reached by 1 of 40 simulated bursts with no offset and by 2 of 20 ordinary bursts. An intrinsic delay that scales as ν⁻² could not be told apart from DM.
- **The second component of FRB 20200401B comes about 7 ms after the first**, with about 10% of its height. **Correction:** an earlier version said 7.38 ± 0.10 ms. That error only counted the noise: with the exact time of each channel the fits give 6.7 to 7.0 ms, depending on the details (`aparte.py`). It is compatible with a copy (same ratio in every band, p = 0.11), but two similar pulses would look the same.
- **One burst cannot show whether the source moves.** That needs a repeat, and Catalog 2 lists none for either.
- **None of the satellites checked shows a gamma-ray flash at that instant** (`satelites.py`). From 8 ms (GBM), 64 ms (BAT) or 50 ms (SPI-ACS) up to 8 s, nothing exceeds 2σ at the burst time, corrected for light travel to each satellite.
  - FRB 20210922E: visible to Fermi/GBM (19° from detector n8) and inside the coded field of view of Swift/BAT (34° off axis). One BAT quadrant has detector noise in 15–25 keV, so we use 50–350 keV and the other three quadrants. The archive has no INTEGRAL data at that time.
  - FRB 20200401B: behind the Earth for Fermi, and Swift pointed elsewhere. INTEGRAL/SPI-ACS was taking data, but the burst came from behind (153° from the axis), where it is less sensitive.
- **This does not rule out a magnetar.** With the gamma-to-radio ratio of [SGR 1935+2154 in 2020](https://arxiv.org/abs/2005.10324), the flash would be about 4 × 10⁻¹¹ erg/cm², of order a thousand times below what GBM can see (rough 5σ limits for 1 s: 3 × 10⁻⁸ in 8–50 keV and 1 × 10⁻⁷ in 50–300 keV, assuming 100 cm² per detector and one typical photon energy per band).
- **No catalogued X-ray or gamma-ray source lies at either position** (`catalogos.py`). The nearest are 0.5° away or more, about four times the CHIME position error. The HEASARC archive lists no Chandra, XMM-Newton or NuSTAR pointing there, so a sensitive look is still missing.
- **Gravitational waves:** LIGO and Virgo were between observing runs on both dates ([O3 ended on 27 March 2020](https://en.wikipedia.org/wiki/List_of_gravitational_wave_observations), [O4 began on 24 May 2023](https://www.ligo.caltech.edu/news/ligo20230524)).

Burst times are those of Catalog 2 (UTC at CHIME, infinite frequency): 2021-09-22 11:23:04.230 and 2020-04-01 01:31:38.869. As a check, the catalogue time of SGR 1935+2154 agrees with the published one to 0.3 ms.

## Limits
- The two-component test was designed after seeing batch 1. Batch 2, which is fainter, did not confirm it at the level set in advance.
- CHIME chose which bursts have measurable scattering by assuming −4, so the sample may lean towards that value.
- The first two fits ignore the smearing inside each channel. Including it moves the overall median to −3.59 (−3.77 to −3.44).
- The first fit uses the nominal centre of each band (725 MHz, for example) instead of the mean of the channels that survived (about 715). With the true frequencies the median moves from −3.80 to −3.82 (−4.00 to −3.69). The table is left as it was.
- That third fit leaves out one detail (`redondeo.py`): CHIME rounds each channel up to the next sample when dedispersing, which widens the pulse by up to 1 ms. Including it, the median is −3.67 and the classes change from 215/25/23/3 to 218/24/21/3. The three unexplained bursts are the same. The table is left as it was.
- A tail that is not a pure exponential, as expected from an extended scattering medium, also makes the fitted index shallower (Pop et al. discuss this).
- The data have a time resolution of 0.983 ms. Baseband data would settle the two-component question.
- Others have measured the index freely in smaller samples: 36 ASKAP bursts ([Scott et al. 2025](https://arxiv.org/abs/2505.17497)) and 8 bursts of one repeater with LOFAR, from −4.5 to −1.7 with large errors ([Gopinath et al. 2024](https://arxiv.org/abs/2305.06393)). In a short literature search we found no larger sample than the one here. We may have missed one.

## Files
- [`ley2_tabla.csv`](ley2_tabla.csv): the index of the 266 bursts with the three fits (m1, m2, and m3 with smearing), the Δχ² of each explanation, and the class.
- `bandas_cat2/`: the eight bands of each burst, ready to fit.
- `ley2_grande.py`, `ley2_analisis.py`, `ley2_candidatos.py`, `ley2_juntas.py`, `ley2_dibujo.py`: download, measurement, tests, summary and figure. `forma.py`, `forma_dibujo.py`: the source tests. `dos_raros.py`, `aparte.py`, `triples.py`, `triples_dibujo.py`: the closer look at the two clear candidates. `tiempo.py`, `satelites.py`, `catalogos.py`, `pistas_dibujo.py`: arrival times, satellites, catalogues and their figure. Comments are in Spanish.

## Also here
- **Bursts rise fast and fall slowly.** In a Takens (delay) plot, 52 of 70 bursts lean to the positive side (p = 0.00003). This is, by algebra, almost the skewness function that Stinebring and Cordes used on pulsars in 1981.
- **Bursts come from everywhere.** The number falls with fluence as a power of −1.53 ± 0.08, close to the −1.5 expected if sources fill space evenly.
- **Proofs in Lean 4** (`lean/`) of the algebra behind these measurements. They do not prove that nature follows it; the data do that work.

Data: CHIME/FRB Collaboration, Catalog 1 (doi:10.11570/21.0007) and Catalog 2 (arXiv:2601.09399, doi:10.11570/25.0066). Analysis made with the help of Claude.

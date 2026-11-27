# Code and data for "Tighter bounds on the quantum capacity of the additive Gaussian noise channel"

This folder contains everything needed to reproduce the figures, the certified lower bounds of Table S1 and the
numerical statements of the paper. Nothing else. The shipped data files are the outputs of the scripts in this
folder, so every figure can be regenerated in seconds from the data, and the data can be regenerated from scratch
with `make_data.py` (hours) and `certify.py` (minutes to hours per code).

## Requirements

Python 3.10 or later with numpy, scipy, mpmath and matplotlib (tested with Python 3.12.8, numpy 2.2.6, scipy 1.18.0, mpmath 1.3.0,
matplotlib 3.11.0). No other dependency. All scripts are run from this folder.

## Files

| File | Content |
|---|---|
| `squeezed_cat.py` | The squeezed cat codes of the paper in the Fock basis: `SqueezedCatCode(alpha, r, p, m)`, its codewords and mean photon number. |
| `nsigma_channel.py` | The channel N_sigma in the Fock basis as loss followed by amplification, and the coherent information of a finite-support input, in double precision. Every double-precision number of the paper comes from `coherent_information()`. |
| `bounds.py` | The closed-form bounds drawn in Figs. 1 and 4: the thermal lower bound, the two published upper bounds and the probe bound B_probe of this paper. |
| `optimize.py` | Nelder-Mead optimisation of (alpha, r, p) at fixed sigma. This is how the codes of Fig. 1 were found. |
| `certify.py` | Rigorous enclosure of the coherent information of a code (the certification section of the Supplemental Material), `certify`, and the re-verification of a certificate from its stored enclosures, `check`. |
| `make_fig1.py`, `make_fig2_fig3.py`, `make_fig4.py`, `make_figS1.py` | The figure scripts, plotting only. |
| `make_data.py` | Computes the two data files behind Figs. 2 and S1. |
| `codes.json` | The 25 codes behind the dots of Fig. 1 (`envelope`, double-precision optimiser output) and the six certified codes of Table S1 (`certified`, exact parameters as strings) with their certificates and enclosures. |
| `data/certificates/a<alpha>_r<r>_p<p>_m<m>_s2_<numerator>-<denominator>.json` | The six certificates, one per row of Table S1, named by the code and the exact sigma^2. Each is self-contained: the parameters, the `2 x L` amplitudes `[sqrt(p) C_0, sqrt(1-p) C_1]` that were certified (doubles, read as exact dyadic rationals), the enclosures of every eigenvalue of the two output blocks, the traces, the flag terms eps and F, the two entropies and I_c, all as decimal intervals. |
| `data/data_fig2.csv` | The 1271 coherent-information values of Fig. 2 (alpha = 0.5 ... 8 in steps of 0.25, r = -2 ... 2 in steps of 0.1). |
| `data/data_figS1.csv` | I_c(sigma) of the 31 codes of Fig. S1 at 38 values of sigma. |

## Reproducing the paper

Figures (seconds each, written next to the scripts with the file names used in `paper_1117/figs/`):

```
python3 make_fig1.py            # fig1.pdf   coherent information of the best code at each sigma, bounds, unknown region
python3 make_fig2_fig3.py       # fig2.pdf   I_c over the (alpha, r) plane at sigma = 1/sqrt(e)
                                # fig3.pdf   Wigner functions of the three codes with alpha = 17/4 (closed form, no data file)
python3 make_fig4.py            # fig4.pdf   upper bounds in the window sigma in [0.6325, 1/sqrt(2)], prints the crossing points
python3 make_figS1.py           # figS1.pdf  I_c(sigma) of every code behind Fig. 1
```

The code highlighted in the text and the numbers quoted there:

```
python3 squeezed_cat.py                                      # alpha = 17/4, r = -1, p = 1/2 at sigma^2 = 46/125: I_c = 3.9040e-4 bits
python3 squeezed_cat.py --alpha 5/2 --r=-3/5 --p 1/2 --s2 0.37                 # parameters as fractions or decimals
```

The crossing of the two published upper bounds and the comparison with B_probe are printed by `make_fig4.py`.

Table S1, re-verification of the shipped certificates (seconds):

```
python3 certify.py check data/certificates/*.json
```

`check` confirms that the stored amplitudes are the code of the stated parameters as built by `squeezed_cat.py` (they agree to
~1e-15, the floating-point environment), then re-assembles the final inequality from the stored eigenvalue enclosures, flag terms
and traces. Every stored decimal is read outward (widened by one unit of its last digit), so the recomputed intervals are again
rigorous enclosures. It prints the Table S1 entry (I_c rounded outward to 9 significant digits). All six print `OVERALL: PASS`.
What `check` does not do is rebuild the interval matrices [Q] and [C], that is `certify`.

Regenerating the data behind the figures (double precision, `nsigma_channel.py`):

```
python3 make_data.py fig2 --procs 8    # data/data_fig2.csv, 1271 evaluations, about an hour on 8 cores
python3 make_data.py figS1 --procs 8   # data/data_figS1.csv, 31 codes x 38 sigma, a few hours on one core
python3 make_fig1.py --verify                    # re-evaluates every code of codes.json and prints the deviation from the stored I_c
```

Regenerating a certificate (rigorous, mpmath interval arithmetic at 200 bits). The code is built from its parameters on L Fock
levels and certified at sigma^2. Parameters and sigma^2 are exact, fractions or decimals (`5/2` or `2.5`), and are stored in the
certificate as typed. A negative fraction needs the `--r=-3/5` form (`--r -0.6` is fine). The smallest case:

```
python3 certify.py certify --alpha 5/2 --r=-3/5 --p 1/2 --L 150 --s2 37/100 --D 280 --procs 8
python3 certify.py check data/certificates/a2.5_r-0.6_p0.5_m3_s2_37-100.json
```

The certificate is written to `data/certificates/a<alpha>_r<r>_p<p>_m<m>_s2_<numerator>-<denominator>.json`, the parameters
printed with `%g` (6 significant digits) and sigma^2 as a reduced fraction. The certified object is the set of double-precision amplitudes the certifier built, which it stores in the
certificate. Rebuilding them on another machine changes them in the last bits (~1e-15) and the last digits of the enclosure with
them, nothing else. Run times of the shipped certificates on 44 to 64 cores: 9 min for L = 150, D = 280, 20 to 31 min for L = 200
to 260, 1.9 h for L = 440, D = 600 and 6.5 h for L = 660, D = 840. The parameters of the three codes found by `optimize.py`
(sigma^2 = 39/100, 79/200, 159/400) are given in `codes.json` with the precision needed to rebuild their amplitudes to 1e-15.

Finding codes (how Fig. 1 was produced, minutes to an hour per sigma):

```
python3 optimize.py --sigma 0.61 --start 4.25,-1,0.5 --starts 4 --procs 4 --out opt_061.json
python3 optimize.py --sigma 0.585 --m 2 --start 1.5,-0.35,0.45 --out m2.json     # the m = 2 search finds nothing positive
```

`--starts N` runs Nelder-Mead N times, from the given start and from N-1 randomly perturbed copies of it, and keeps the best. The
dots of Fig. 1 were obtained by continuation, each sigma started from the code found at the neighbouring sigma (`codes.json`).

## Table S1 and the certificates

| sigma^2 | alpha, r, p | L | D | certificate (`data/certificates/`) | enclosure of I_c (bits) |
|---|---|---|---|---|---|
| 46/125 | 17/4, -1, 1/2 (highlighted in the text) | 240 | 390 | `a4.25_r-1_p0.5_m3_s2_46-125.json` | [3.90399122, 3.90399203] e-4 |
| 46/125 | 17/4, 6/5, 1/2 | 200 | 350 | `a4.25_r1.2_p0.5_m3_s2_46-125.json` | [1.15612896, 1.15620822] e-6 |
| 37/100 | 5/2, -3/5, 1/2 | 150 | 280 | `a2.5_r-0.6_p0.5_m3_s2_37-100.json` | [1.54090020, 1.54090025] e-3 |
| 39/100 | 5.027, -0.972, 0.448 | 260 | 400 | `a5.02686_r-0.971621_p0.447809_m3_s2_39-100.json` | [7.36774489, 7.36783261] e-6 |
| 79/200 | 7.537, -1.171, 0.459 | 440 | 600 | `a7.53703_r-1.1712_p0.458678_m3_s2_79-200.json` | [7.01468664, 7.03365963] e-8 |
| 159/400 | 10.322, -1.326, 0.466 | 660 | 840 | `a10.3222_r-1.3258_p0.466_m3_s2_159-400.json` | [1.06019629, 5.32634110] e-10 |

The enclosure is of I_c(rho, T_D o N_sigma), the coherent information through the channel followed by the cutoff-erasure
map (keep the Fock levels below D, send the rest to a flag state). Its lower end is a lower bound on I_c(rho, N_sigma) by data
processing, and hence on Q(N_sigma).

## Conventions

sigma^2 is the displacement variance per quadrature with vacuum variance 1/2, so N_sigma has quantum capacity zero for
sigma >= 1/sqrt(2) and the thermal lower bound -log2(e sigma^2) vanishes at sigma = 1/sqrt(e).
D(alpha) = exp[alpha (a^dag - a)] with alpha > 0, S(r) = exp[r (a^2 - a^dag^2)/2] with r real, r < 0 stretches each cat
component along its displacement. The codewords are C_j = Pi_j D(alpha) S(r)|0> normalised, with Pi_j the projector on the
Fock levels n = j (mod m), which equals the rotated superposition written in the paper. Entropies and coherent
information are in bits. N_sigma is evaluated as a pure-loss channel of transmissivity 1/(1 + sigma^2) followed by a
quantum-limited amplifier of gain 1 + sigma^2.

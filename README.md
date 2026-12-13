# Adaptive bit and power loading for OFDM with a multi-level SNR gap

MATLAB code accompanying the paper:

> **Adaptive bit and power loading for OFDM systems with multi-level SNR gap**<br>
> Hocine Ait-Saadi, Nesrine Amirouche, Fatiha Zoubiri<br>
> *Telecommunication Systems*, Springer Nature, 2026.<br>
> DOI: [10.1007/s11235-026-01560-7](https://doi.org/10.1007/s11235-026-01560-7)<br>
> Received 23 March 2026, accepted 14 November 2026.

### Authors

| Author | Affiliation | Contact |
| --- | --- | --- |
| Hocine Ait-Saadi (corresponding author) | Laboratoire DIC, Department of Electronics, University Saad Dahlab Blida 1, Algeria | aitsaadi_hocine@univ-blida.dz · ORCID [0000-0001-6954-0847](https://orcid.org/0000-0001-6954-0847) |
| Nesrine Amirouche | Laboratoire DIC, Department of Electronics, University Saad Dahlab Blida 1, Algeria | amirouche_nesrine@univ-blida.dz |
| Fatiha Zoubiri | Laboratoire DIC, University Saad Dahlab Blida 1, Algeria | fatihazoubiri77@gmail.com |

Most discrete bit-loading algorithms assume a single SNR gap, independent of
the constellation carried by each sub-channel. That assumption holds for
square M-QAM but not for M-PSK, whose gap grows with the constellation order.
This code implements a loading algorithm in which the gap is indexed on the
number of bits allocated, together with the constant-gap baselines it is
compared against.

## Requirements

MATLAB R2018a or later, with the Communications Toolbox (`qammod`, `pskmod`).
No other dependency.

## Contents

| File | Role |
| --- | --- |
| `plot_allocation.m` | bit allocation on one channel realization, proposed scheme against a constant gap |
| `plot_allocation_bmax.m` | the same realization at two constellation ceilings and two target rates |
| `plot_ser_figures.m` | Figs. 4 and 5 of the paper: SER violations of the constant gap and achieved SER per modulation level, over the 1000 realizations |
| `config_params.m` | every system, channel and algorithm parameter; the only place to edit |
| `revlib.m` | function library: constellations, reference gap, allocators, error-rate evaluation |
| `data/h_finale.mat` | 1000 UWB CM1 channel impulse responses (Saleh–Valenzuela, residential LOS) |

## Running

From this directory:

```matlab
>> plot_allocation
>> plot_allocation_bmax
>> plot_ser_figures
```

Each script prints a short summary and draws one figure. The channel
realization is selected by the `REALIZATION` constant at the top of each file.

## Parameters

All of them live in `config_params.m`. The defaults are those of the paper:

| | |
| --- | --- |
| Sub-channels | `N = 128`, spacing 4.125 MHz over a 528 MHz band |
| Target rate | `Bt = 358` bits per OFDM symbol |
| Constellation ceiling | `bmax = 6` (BPSK, QPSK, 8PSK, 16QAM, 32QAM, 64QAM) |
| Target symbol error rate | `1e-6` per sub-channel |
| Per-sub-channel power | −35.14 dBm, from the FCC −41.3 dBm/MHz emission limit |
| Noise PSD | −114 dBm/MHz |

Raising `bmax` to 8 adds 128QAM and 256QAM; the modulation table in
`config_params.m` is declared up to that point.

## Algorithms in `revlib.m`

| Handle | Scheme |
| --- | --- |
| `alloc_proposed` | two-stage loading under the multi-level gap table |
| `alloc_constant` | the same procedure with a single gap value, the constant-gap baseline |
| `alloc_greedy_fill` | greedy bit filling under a constant gap |
| `alloc_greedy_remove` | greedy bit removal under a constant gap |
| `alloc_papandreou` | the efficient discrete loading of Papandreou and Antonakopoulos |
| `alloc_hh` | Hughes-Hartogs loading, exhaustive one bit at a time |
| `alloc_uniform` | uniform loading, lower reference |
| `achieved_ser` | symbol error rate actually obtained, from the power allocated |

Every allocator shares the interface `[b, Pk, ops] = alloc_xxx(g, P)`, where
`g` is the 1×N gain-to-noise vector, `P` the configuration struct, `b` the
integer bit allocation, `Pk` the allocated power in watts, and `ops` a struct
of operation counters.

## Reference gap

`revlib.ref_gap(SER, M, family)` returns the SNR gap of a constellation from
its geometry rather than from a family-specific formula:

```
Gamma = 2 * [Qinv(SER/Nv)]^2 / (dmin^2 * (M-1))
```

with `dmin` the minimum distance of the constellation normalised to unit
average energy and `Nv` its mean number of nearest neighbours. This reduces to
the classical expressions for M-PSK and square M-QAM, and also covers cross
constellations such as 32QAM, for which the square M-QAM expression is not
valid.

## Reproducibility

`config_params.m` fixes the random seed (`P.seed`) and every numerical
parameter. No value is hard-coded anywhere else.

## Citing

If this code is useful to you, please cite the paper:

H. Ait-Saadi, N. Amirouche, and F. Zoubiri, "Adaptive bit and power loading
for OFDM systems with multi-level SNR gap," *Telecommunication Systems*, 2026,
doi: 10.1007/s11235-026-01560-7.

```bibtex
@article{AitSaadi2026multigap,
  author  = {Ait-Saadi, Hocine and Amirouche, Nesrine and Zoubiri, Fatiha},
  title   = {Adaptive bit and power loading for {OFDM} systems with multi-level {SNR} gap},
  journal = {Telecommunication Systems},
  year    = {2026},
  publisher = {Springer Nature},
  doi     = {10.1007/s11235-026-01560-7},
  url     = {https://doi.org/10.1007/s11235-026-01560-7}
}
```

Volume, issue and page numbers will be added once the article is assigned
to an issue.

## License

See `LICENSE`.

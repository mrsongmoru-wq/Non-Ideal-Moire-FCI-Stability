# Non-Ideal Moiré FCI Stability

This repository provides a single-particle screening workflow for a question
that normally requires a much more expensive many-body calculation: does a
realistic, non-ideal moiré band contain a geometrically favorable component
that can support a fractional Chern insulator (FCI)?  The workflow was
developed for the tMBG study in Ref. [1].

The calculation uses a weak perpendicular magnetic field as a resolution
probe.  The field separates components hidden inside the same zero-field band;
the code identifies the near-ideal magnetic subband and projects it back onto
the original zero-field eigenstates.  The main result is therefore not merely
a magnetic spectrum, but the **momentum-resolved distribution of the candidate
ideal component in the non-ideal zero-field band**.

This is an FCI-stability diagnostic, not a replacement for exact
diagonalization, DMRG, or another interacting calculation.  It identifies
favorable single-particle structure and supplies a controlled target for the
many-body analysis.

## Why non-ideal bands need a component-resolved test

The exact Landau-level mapping and the vortexability construction identify
the geometric structure that makes ideal Chern bands favorable for FCI
wavefunctions [2,3].  Realistic continuum models, however, include
relaxation, remote hopping, displacement fields, and substrate potentials.
These effects make the Berry curvature and Quantum Metric nonuniform, so
testing only globally ideal bands would exclude much of the physically
relevant parameter space.

A single global geometry score can also hide internal structure.  The tMBG
case studied here contains a near-ideal component embedded in a non-ideal
parent band.  The weak-field calculation resolves that component without
assuming that the full zero-field band is ideal, then locates it again at zero
field.

## Choose the calculation you need

| Goal | Entry point | Role |
| --- | --- | --- |
| Identify and map the ideal component of a non-ideal band | `examples/run_tmbg_stability_check.jl` | Primary, independent hybrid-Wannier workflow |
| Export the conventional LL magnetic spectrum | `reference_methods/landau_level/compute_ll_magnetic_spectrum.py` | Standard-method comparison reference |
| Plot an exported LL magnetic spectrum | `reference_methods/landau_level/plot_ll_magnetic_spectrum.py` | Standard-method comparison reference |
| Compute LL Berry curvature, Quantum Metric, and trace condition | `reference_methods/landau_level/compute_ll_quantum_geometry.py` | Standard-method comparison reference |

The hybrid-Wannier calculation does not read LL eigenstates, LL geometry, or a
fitted LL wavefunction.  The LL implementation is included as a conventional
Landau-level-expansion benchmark [2] for methodological comparison.

## Quick start: primary hybrid-Wannier workflow

Julia 1.10 or newer is recommended.

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. examples/run_tmbg_stability_check.jl
```

The second command executes the tMBG workflow for the hWF field direction
that matches the conventional LL reference.

1. construct the zero-field tMBG continuum bands;
2. build the magnetic hybrid-Wannier basis and export the full magnetic
   spectrum;
3. select the isolated target subband and compute its multiband-covariant
   geometry;
4. lift the target state to the common plane-wave basis;
5. project it onto the zero-field bands and save the ideal-component
   distribution.

Results are written to `results/tmbg_pq1_20_lg11_smax5_signm1/` by default.
The case metadata records `hwf_field_sign=-1`. The projection summary reports
the six sublattice populations and the integrated zero-field target-band
weight. To reproduce the historical field direction, use
`julia --project=. examples/run_tmbg_stability_check.jl --field-sign 1`.
Its default output directory is `results/tmbg_pq1_20_lg11_smax5/`. The workflow
checks the field sign before reusing a magnetic model cache.

To plot the two main observables:

```bash
python -m pip install -r requirements-plot.txt
python examples/plot_magnetic_spectrum.py
python examples/plot_ideal_component_projection.py
```

## Quick start: conventional LL comparison

Create a separate Python environment and install:

```bash
python -m pip install -r requirements-ll.txt
```

First run the small installation checks:

```bash
python reference_methods/landau_level/compute_ll_magnetic_spectrum.py --quick
python reference_methods/landau_level/compute_ll_quantum_geometry.py --quick
```

These quick calculations are deliberately unconverged.  The paper-scale
geometry reference is generated with:

```bash
python reference_methods/landau_level/compute_ll_quantum_geometry.py \
  --nll 400 --nk1 40 --nk2 16 --band-start 82 \
  --geometry-backend block --jobs 8 \
  --output results/ll_reference/quantum_geometry.npz

python reference_methods/landau_level/plot_ll_quantum_geometry.py \
  --input results/ll_reference/quantum_geometry.npz
```

When `--jobs` is larger than one, set the BLAS thread count to one to avoid
oversubscription.  The versioned converged output is in
`reference/tmbg_pq1_20_ll_nll400_40x16/`.

## What is saved

The primary workflow saves:

- the complete magnetic-subband spectrum;
- local Berry curvature, Quantum Metric, and trace-condition data;
- multiband overlap diagnostics;
- raw and C3-restored momentum-resolved ideal-component weights;
- integrated weights on each retained zero-field band;
- a zero-field path spectrum for the projection plot.

The LL comparison saves its magnetic spectrum separately and stores Berry
curvature, metric trace, trace excess, determinant condition, Chern number,
and integrated trace-condition measures in one portable `.npz` file.

## Field direction and projection benchmark

The tMBG comparison uses twist angle `1.04 deg`, `kappa=0.70`,
displacement potential `50 meV`, hBN sublattice potential `-30 meV`,
and flux magnitude `1/20` per moiré cell. The hWF code uses the Wang
momentum coordinates and implements `ky -> ky - signB*x/lB^2`. The
positive-field setting of the conventional LL code has
`kx -> kx - y/lB^2` in its Landau gauge. In the Wang Landau gauge
the equivalent coupling is `ky -> ky + x/lB^2`, corresponding to
`signB=-1`. The valley and layer potentials are fixed in this comparison.

The archived hWF reference uses `signB=+1`, six active zero-field bands,
`lg=11` and `smax=5`. Its selected branch lies close in energy to the
conventional LL reference but has a different orbital composition.
Diagonalizing the continuum Hamiltonian in oscillator bases of both
orientations and projecting on the same centered `40 x 40` moiré
parallelogram reproduces the archived hWF map for `signB=+1`
(Pearson correlation 0.995 of the raw momentum weights). Reversing the
field increases the LL branch's $B_3$ population from 49.4% to 99.8%
and moves its maximum zero-field projection weight to physical $K'$.
The hWF calculation with the matching sign exhibits the same change.

The integrated projection weights depend on the real-space cell and the
gauge used to identify magnetic and ordinary wavefunctions. Compare
weights using a common cell, gauge and zero-field band. The per-sublattice
populations are invariant under a scalar gauge change.

The conventional LL geometry reference uses band `82`, `NLL=400` and a
`40 x 16` mesh. It has `|C|=1` and integrated trace excess
`eta=0.098808121157`. The historical hWF spectrum and projection remain
under `reference/tmbg_pq1_20_lg11_smax5/`.

## Repository guide

Readable entry points:

- `examples/run_tmbg_stability_check.jl` — complete primary calculation;
- `examples/plot_magnetic_spectrum.py` — hybrid-Wannier spectrum plot;
- `examples/plot_ideal_component_projection.py` — zero-field ideal-component
  distribution;
- `reference_methods/landau_level/README.md` — LL comparison instructions.

Technical material:

- `src/` — hybrid-Wannier continuum, magnetic, geometry, and projection
  modules;
- `reference_methods/landau_level/` — conventional LL Hamiltonian, spectrum,
  geometry, and plotting code;
- `docs/technical_method.md` — basis conventions, geometry definitions, and
  numerical details;
- `reference/` — lightweight outputs of the validated calculations.

## Scope, origin, and license

The implemented and validated material backend is twisted monolayer-bilayer
graphene (tMBG), using the continuum-Hamiltonian structure of Ref. [6].  The
architecture can be extended to other continuum-model moiré systems by
supplying their Hamiltonian, lattice conventions, local orbital basis, field
coupling, and reciprocal-space sewing maps.

The hybrid-Wannier implementation is based on Xiaoyu Wang's
[`Hofstadter-TBG`](https://github.com/xywang2017/Hofstadter-TBG) project and
the Wang--Vafek hybrid-Wannier magnetic-translation construction [4,5].  This
repository adds the tMBG continuum model, generalized nonorthogonal solve,
common-basis lifting, multiband geometry, overlap diagnostics, and zero-field
component projection.  The conventional LL implementation is supplied as an
independent comparison reference.

The code is distributed under GNU GPL v3.0; see `LICENSE`.

## References

- [1] M. Song and K. Chang,
  *[Fractional Chern Insulators Transition in Non-ideal Flat Bands of Twisted
  Mono-bilayer Graphene](https://arxiv.org/abs/2511.12231)*,
  arXiv:2511.12231 (2025).
- [2] J. Wang, J. Cano, A. J. Millis, Z. Liu, and B. Yang, *Exact Landau Level
  Description of Geometry and Interaction in a Flatband*, Phys. Rev. Lett.
  **127**, 246403 (2021).
- [3] P. J. Ledwith, A. Vishwanath, and D. E. Parker, *Vortexability: A Unifying
  Criterion for Ideal Fractional Chern Insulators*, Phys. Rev. B **108**,
  205144 (2023).
- [4] X. Wang and O. Vafek, *Narrow bands in magnetic field and strong-coupling
  Hofstadter spectra*, Phys. Rev. B **106**, L121111 (2022).
- [5] X. Wang and O. Vafek, *Revisiting Bloch electrons in a magnetic field:
  Hofstadter physics via hybrid Wannier states*, Phys. Rev. B **108**, 245109
  (2023).
- [6] Z. Ma *et al.*, *Topological flat bands in twisted trilayer graphene*,
  Science Bulletin **66**, 18–22 (2021).

BibTeX entries are collected in `CITATION.bib`.

## Tests

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

The LL installation checks shown above additionally exercise both new Python
entry points.

## Contact

For any academic questions regarding this code or the associated article,
please contact:

- [mrsong@semi.ac.cn](mailto:mrsong@semi.ac.cn)
- [Flyingmrsong@163.com](mailto:Flyingmrsong@163.com)

## Citation

If you find this code useful, please cite the associated article [1]:

```bibtex
@misc{SongChang2025FCITransition,
  title        = {Fractional Chern Insulators Transition in Non-ideal Flat
                  Bands of Twisted Mono-bilayer Graphene},
  author       = {Song, Moru and Chang, Kai},
  year         = {2025},
  eprint       = {2511.12231},
  archivePrefix = {arXiv},
  primaryClass = {cond-mat.mes-hall},
  doi          = {10.48550/arXiv.2511.12231},
  url          = {https://arxiv.org/abs/2511.12231}
}
```

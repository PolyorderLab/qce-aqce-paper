# QCE/AQCE: data, code, and figures

Companion materials for **Improved Density Functionals for Predicting Block
Copolymer Domain Structure and Phase Behavior**, by Yi-Xin Liu.

The paper introduces the quadratic-connectivity entropic (QCE) density
functional and its adaptive-stiffness extension, AQCE. This repository provides
the numerical results, model implementations, and plotting scripts behind the
AB-diblock and symmetric ABA-triblock comparisons.

You can inspect the data and reproduce the figures without Polyorder.jl or
running any new simulations.

## Start here

| I want to… | Where to start |
|---|---|
| Find a figure and its source tables | [Data guide](DATA_GUIDE.md#figures-and-source-data) |
| Understand model names, columns, and units | [Reading the tables](DATA_GUIDE.md#reading-the-tables) |
| Regenerate the figures | [Reproduction instructions](REPRODUCING.md#reproduce-the-figures) |
| Recalculate strong-segregation errors from density samples | [Profile check](#check-the-strong-segregation-benchmark) |
| Inspect the model implementation | [Paper-specific source](SOFTWARE.md#paper-specific-source) |
| Rerun numerical calculations | [Numerical calculations](REPRODUCING.md#numerical-calculations) |

The figures are supplied as SVG files, which you can open in a browser. After
installing the [figure-generation tools](SOFTWARE.md#tools-for-figure-generation),
run these commands from the repository root to verify the files and redraw them:

```sh
sha256sum --check checksums.sha256
./reproduce_figures.sh
```

## Check the strong-segregation benchmark

The [profile supplement](results/bvk_strong_segregation_extension/strong-segregation-profile-check.zip)
contains the aligned density profiles, native SCFT samples, and a Python
script that calculates both errors in Figure 5 for all six models across
105 states (χN = 36–50). It uses only the Python standard library and
does not read the reported error summaries.

From the repository root, run:

```sh
unzip results/bvk_strong_segregation_extension/strong-segregation-profile-check.zip -d profile-check
python3 profile-check/check-profile-samples.py profile-check
```

The columns give the model identifier, mean absolute relative period error
(%), and mean profile RMS error. For example, the AQCE row (`bvk2`) gives
1.187% and 0.01636. The script checks the averages from stored samples.
It does not rerun the field solvers or repeat the profile alignment.

## Repository contents

- [`results/`](results/): numerical tables, figures, and dataset-specific notes.
- [`src/`](src/): Julia implementations of the density functionals and numerical methods.
- [`scripts/`](scripts/): calculation, analysis, validation, and plotting scripts.
- [`test/`](test/): numerical and plotting tests. Some require additional
  campaign files; see the [reproduction guide](REPRODUCING.md).
- [`accepted_roots/`](accepted_roots/): phase-boundary coordinates and associated
  resolution, provenance, and crossing evidence.
- [`SOFTWARE.md`](SOFTWARE.md): dependencies, version records, and software availability.

In filenames and tables, `bvk2_fixed` identifies QCE and `bvk2` identifies AQCE.
See the [model-name key](DATA_GUIDE.md#model-names) for the comparison models.

## Software access and reuse

Paper-specific code is included. Public software dependencies are linked in
[SOFTWARE.md](SOFTWARE.md), rather than copied into this repository. SCFT
calculations used the private Polyorder.jl package, whose source is not included.
The supplied SCFT results are sufficient for figure reproduction. See
[REPRODUCING.md](REPRODUCING.md) for the requirements of new calculations.

For questions about the materials or permission to reuse them, contact
Yi-Xin Liu at [lyx@fudan.edu.cn](mailto:lyx@fudan.edu.cn).

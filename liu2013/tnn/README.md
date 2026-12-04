# Third-nearest-neighbor tight-binding model

Created: 2026-12-04  
Last updated: 2026-12-04

## Overview

This program calculates the electronic band structures of monolayer
transition metal dichalcogenides (TMDs) using the three-band
tight-binding model with up to third-nearest-neighbor (TNN)
hoppings proposed by Liu et al. (2013).

The Hamiltonian is constructed using Eqs. (13)–(22), with the
lattice constants from Table II and the 19 tight-binding
parameters from Table III.

Both GGA and LDA parameter sets are available for six materials:
MoS2, WS2, MoSe2, WSe2, MoTe2, and WTe2.

Spin-orbit coupling (SOC) can optionally be included using
Eq. (27) and the SOC parameters from Table IV.

The Hamiltonian size is 3 × 3 without SOC and 6 × 6 with SOC.
Second-order SOC corrections are not included.

## Directory structure

```
tnn/
├── README.md
├── Makefile
├── input.in
├── liu2013_tnn.f90
├── eb-edit.py
├── sample-tnn.pdf
└── sample-tnn-soc.pdf
```

## Requirements

- GNU Fortran (gfortran)
- LAPACK / BLAS
- GNU Make
- Python 3
- gnuplot

Note: This program has been tested on macOS (Apple M4).
Operation on Linux and Windows (MSYS2) has not yet been verified.

## Input parameters

All input parameters are specified in `input.in`.
Recompilation is not required when changing these parameters.

| Parameter | Description | Default |
|---|---|---|
| `material` | Material index | 1 |
| `method` | Exchange-correlation approximation | 1 |
| `soc` | Spin-orbit coupling | 0 |
| `nk` | Number of divisions for the Γ–K distance | 20 |
| `kunit` | Unit of k-path distance | 1 |
| `np` | Number of k-path points | 4 |
| `point_label` | Labels of k-path points | Γ, K, M, Γ |
| `point` | Reciprocal lattice coordinates | See below |

### Materials

| Index | Material |
|---|---|
| 1 | MoS₂ |
| 2 | WS₂ |
| 3 | MoSe₂ |
| 4 | WSe₂ |
| 5 | MoTe₂ |
| 6 | WTe₂ |

### Methods

| Index | Method |
|---|---|
| 1 | GGA |
| 2 | LDA |

### Spin-orbit coupling

| Index | Description |
|---|---|
| 0 | Without SOC |
| 1 | With SOC |

### k-path distance units

| Index | Unit |
|---|---|
| 1 | Normalized (K–M = 1) |
| 2 | Reciprocal-space distance ($a_{\mathrm{B}}^{-1}$) |
| 3 | Reciprocal-space distance (Å⁻¹) |

Here, $a_{\mathrm{B}}$ is the Bohr radius.

### k-path

The reciprocal lattice vectors are defined as

$$
\mathbf{b}_1 = \frac{2\pi}{a}
\left(1,-\frac{1}{\sqrt{3}}\right),
\quad
\mathbf{b}_2 = \frac{2\pi}{a}
\left(0,\frac{2}{\sqrt{3}}\right),
$$

where $a$ is the lattice constant.

Each k-point is specified in reciprocal lattice coordinates:

$$
\mathbf{k} = k_1\mathbf{b}_1 + k_2\mathbf{b}_2.
$$

The default k-path is Γ–K–M–Γ.

| Point | Coordinates $(k_1,k_2)$ |
|---|---|
| Γ | (0, 0) |
| K | (2/3, 1/3) |
| M | (1/2, 1/2) |

An arbitrary k-path can be specified by modifying
`np`, `point_label`, and `point` in `input.in`.

The number of k-path points must be between 2 and 20.

## How to use

### 1. Configure the Makefile

Select the appropriate library settings according to your
operating system.

For Linux, Windows (MSYS2), or macOS:

```makefile
LIBS = -llapack -lblas
```

For macOS, the Accelerate framework can also be used:

```makefile
LIBS = -framework Accelerate
```

### 2. Set the input parameters

Edit `input.in` according to the desired calculation conditions.

Set `soc = 0` for calculations without SOC or
`soc = 1` for calculations with SOC.

### 3. Compile and run

Run the following command in the `tnn/` directory:

```bash
make
```

To remove the executable:

```bash
make clean
```

### 4. Process the energy band data

For example, for MoS₂ with GGA parameters:

Without SOC:

```bash
python3 eb-edit.py MoS2-GGA-tnn.ebraw
```

With SOC:

```bash
python3 eb-edit.py MoS2-GGA-tnn-soc.ebraw
```

This script sorts the energy band data and automatically
generates a gnuplot script using the k-path information
stored in the raw data file.

### 5. Plot the energy bands

Without SOC:

```bash
gnuplot MoS2-GGA-tnn.plt
```

With SOC:

```bash
gnuplot MoS2-GGA-tnn-soc.plt
```

The plotting settings can be modified directly in the
generated `.plt` file.

The output mode is specified by `output`:

| Value | Output |
|---|---|
| 1 | Display |
| 2 | PDF |

## Output files

For example, for MoS₂ with GGA parameters:

| File | Description |
|---|---|
| `MoS2-GGA-tnn.ebraw` | Raw energy band data with header information |
| `MoS2-GGA-tnn.eb` | Sorted energy band data |
| `MoS2-GGA-tnn.plt` | Automatically generated gnuplot script |
| `MoS2-GGA-tnn.pdf` | Energy band plot (optional) |
| `error.log` | Error information (if an error occurs) |

When SOC is enabled, `-soc` is appended to the model name
in the output filenames.

The first line of the `.ebraw` file contains the material,
exchange-correlation approximation, and tight-binding model.

For example:

Without SOC:

```text
MoS2 GGA TNN
```

With SOC:

```text
MoS2 GGA TNN-SOC
```

In the numerical data section, the first column represents
the distance along the k-path in the unit specified by
`kunit`, and the second column represents the energy in eV.

The number of energy bands is 3 without SOC and 6 with SOC.

Existing output files with the same name are overwritten
when regenerated.

## Sample results

The calculated energy band structures are provided in
the following PDF files:

- [Without SOC](sample-tnn.pdf)
- [With SOC](sample-tnn-soc.pdf)

The GGA results can be compared with Figs. 4 and 6(d–f)
of Liu et al. (2013).

## References

[1] G.-B. Liu, W.-Y. Shan, Y. Yao, W. Yao, and D. Xiao,
"Three-band tight-binding model for monolayers of group-VIB
transition metal dichalcogenides,"
Phys. Rev. B **88**, 085433 (2013).  
https://doi.org/10.1103/PhysRevB.88.085433
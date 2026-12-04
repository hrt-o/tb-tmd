# tb-tmd

**tb-tmd** is a collection of Fortran programs for calculating the electronic structure of transition metal dichalcogenides (TMDs) using tight-binding (TB) models.

## Directory structure

```
tb-tmd/
├── .gitignore
├── README.md
└── liu2013/
    ├── nn/
    └── tnn/
```

### liu2013

Implementation of the three-band tight-binding model for monolayer TMDs proposed by Liu et al. [1].

The model covers six materials: MoS₂, WS₂, MoSe₂, WSe₂, MoTe₂, and WTe₂, using tight-binding parameters obtained from GGA and LDA calculations.

- **[nn/](liu2013/nn/)** : Energy band calculations with nearest-neighbor hopping.
- **[tnn/](liu2013/tnn/)** : Energy band calculations with hopping up to third-nearest neighbors.

Both models support calculations with and without spin-orbit coupling (SOC).

## Requirements

- GNU Fortran (gfortran)
- LAPACK / BLAS
- GNU Make
- Python 3
- gnuplot

Note: These programs have been tested on macOS (Apple M4). Operation on Linux and Windows (MSYS2) has not yet been verified.

## How to use

Go to the directory of the desired model and type `make` to compile and run the program.

Modify the library settings in the `Makefile` according to your operating system, if necessary.

Calculation conditions, including spin-orbit coupling, can be specified in `input.in`.

For details on input parameters and calculation procedures, refer to the `README.md` in each model directory.

## References

[1] G.-B. Liu, W.-Y. Shan, Y. Yao, W. Yao, and D. Xiao,
"Three-band tight-binding model for monolayers of group-VIB transition metal dichalcogenides,"
Phys. Rev. B **88**, 085433 (2013).  
https://doi.org/10.1103/PhysRevB.88.085433
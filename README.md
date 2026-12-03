# UASE

Code and data accompanying the paper **“An Unbalanced and Asymmetric Sawyer-Eliassen Equation and Its Application in a Tropical Cyclone-like Vortex”** by Ruicong Qin and Zhanhong Ma.

## Overview

This repository provides the Fortran implementation of the unbalanced and asymmetric Sawyer–Eliassen (UASE) framework and Python scripts for analyzing and visualizing the diagnostic results. It includes idealized tropical cyclone experiments and an application to Typhoon Francisco (2013) simulated with the Weather Research and Forecasting (WRF) model.

The diagnostics examine secondary circulations and associated tangential wind tendencies arising from balanced and unbalanced processes, including asymmetric pressure and potential temperature perturbations, diabatic heating, and momentum forcing.

## Repository structure

```text
UASE/
├── README.md
├── ideal/
│   ├── main.f90
│   ├── ag_oscillation.f90
│   ├── heatloc.f90
│   ├── mmtloc.f90
│   ├── theta.dat
│   ├── prs.dat
│   └── Python analysis and plotting scripts
└── real_case/
    ├── symUW_diagnosis_24haved.f90
    ├── asym.f90
    └── Python analysis and plotting scripts
```

## Requirements

- A Fortran compiler supporting the source's direct-access binary I/O and, for the real-case programs, the `CONVERT='big_endian'` extension (e.g., GNU Fortran).
- Python 3 and the packages listed in `requirements.txt`.
- Sufficient memory and disk space for the WRF-derived Fourier fields.

Install the Python dependencies:

```bash
python -m pip install -r requirements.txt
```

The dependency versions and compiler configuration have not yet been validated in a clean environment. Compile each Fortran program separately because the programs define modules with overlapping names.

## 1. Idealized experiments

### 1.1 Basic diagnosis

The `ideal/` directory contains the idealized vortex experiments. The radial and vertical grid spacings are 1 km and 0.5 km, respectively, with 301 radial and 41 vertical grid points.

`theta.dat` and `prs.dat` contain the boundary profiles of potential temperature and pressure, respectively, and are provided in this package for convenience. Alternatively, users may provide their own data or construct physically reasonable profiles using mathematical functions, provided that the input format and dimensions are preserved.

From the repository root:

```bash
cd ideal
gfortran -O2 main.f90 -o main
./main
```

On Windows, the executable can be named `main.exe` and launched with `.\main.exe` in PowerShell.

The program constructs the background vortex when `avephys.dat` is absent and diagnoses the balanced and axisymmetric unbalanced secondary circulations. It produces:

| File | Contents |
| --- | --- |
| `avephys.dat` | Background tangential wind, potential temperature, density and pressure |
| `balancedSE.dat` | Balanced radial and vertical velocities and tangential wind tendencies for combined heating and momentum forcing, heating alone, and momentum forcing alone |
| `sym.dat` | Axisymmetric unbalanced circulation, tangential wind tendencies and perturbation fields |

Existing files are reused by `main.f90`. After changing the background state or forcing parameters, move or remove the relevant generated files before rerunning the diagnostics.

### 1.2 Sensitivity experiments

Run the following programs after the basic diagnosis:

```bash
gfortran -O2 ag_oscillation.f90 -o ag_oscillation
./ag_oscillation
gfortran -O2 heatloc.f90 -o heatloc
./heatloc
gfortran -O2 mmtloc.f90 -o mmtloc
./mmtloc
```

| Program | Purpose | Output |
| --- | --- | --- |
| `ag_oscillation.f90` | Diagnosis associated with prescribed agradient wind perturbations | `dual_Vag.dat` |
| `heatloc.f90` | Sensitivity to the radial location of asymmetric diabatic heating | `onlyheat_loc_rXXX.dat` |
| `mmtloc.f90` | Sensitivity to the radial location of asymmetric momentum forcing | `onlymmts_loc_rXXX.dat` |

The location experiments use 22 forcing-center radii between 10 and 150 km. The three-digit suffix `XXX` denotes the radius in kilometers. The prescribed asymmetric forcing has azimuthal wavenumber 1; the current location experiments evaluate one azimuthal slice.

### 1.3 Visualization

Run the plotting scripts from `ideal/` after generating the required data.

| Script | Analysis or visualization |
| --- | --- |
| `basic_u_v_w_pt_vtend.py` | Background fields and balanced diagnostics |
| `ag_axis_new.py` | Axisymmetric agradient wind diagnostics |
| `vtend_by_symmetric.py` | Axisymmetric tangential wind tendency diagnostics |
| `dual_jets_oscillation.py` | Dual-jet oscillation diagnostics |
| `sensi_location.py` | Radial-location sensitivity experiments |
| `fig_pert_II.py` | Prescribed perturbation visualization |
| `midlevel maxima.py` | Midlevel maxima analysis |
| `symmetric_external_forces.py` | Prescribed symmetric external forcing |

For example:

```bash
python basic_u_v_w_pt_vtend.py
python sensi_location.py
```

## 2. Application to Typhoon Francisco (2013)

The `real_case/` directory contains diagnostic programs and plotting scripts for the WRF-simulated typhoon. The cylindrical diagnostic grid consists of 101 radial points, 41 vertical points and, for asymmetric diagnostics, 360 azimuthal points. The radial, vertical and azimuthal grid spacings are 3 km, 0.5 km and 1 degree, respectively. The programs use 24 hourly samples.

### 2.1 Input data

The preprocessed WRF data used in this study are available upon request
from the corresponding author, Zhanhong Ma
([mazhanhong17@nudt.edu.cn](mailto:mazhanhong17@nudt.edu.cn)).

All real-case binary data are stored in big-endian format. The Fourier-decomposed
fields contain five azimuthal wavenumber components (0–4), with wavenumber 1
selected for the asymmetric diagnosis in `asym.f90`. The corresponding
Fortran array order is `(wavenumber, azimuth, radius, height, time)`.

### 2.2 Balanced and axisymmetric unbalanced diagnosis

From the repository root, enter `real_case/` and place the required input files in the working directory.

```bash
cd real_case
gfortran -O2 symUW_diagnosis_24haved.f90 -o symUW
./symUW
```

The program constructs a gradient wind-balanced reference state, estimates frictional momentum forcing, diagnoses balanced secondary circulations using the Heng and Holton formulations of the Sawyer–Eliassen equation, and diagnoses axisymmetric unbalanced circulations using UASE.

### 2.3 Asymmetric diagnosis

`asym.f90` diagnoses the responses to wavenumber-1 pressure and potential temperature perturbations, momentum forcing and diabatic heating separately at all 360 azimuthal grid points.

After these checks and corrections:

```bash
gfortran -O2 asym.f90 -o asym
./asym
```

Required intermediate inputs are `gradientwinds.dat` and `uw_by_Holton_fullSE.dat`, in addition to the preprocessed atmospheric fields.

The output consists of `asymXXX_in.dat` and `asymXXX_ex.dat`, where `XXX` is the azimuthal grid index (001–360).

| Record | `asymXXX_in.dat` | `asymXXX_ex.dat` |
| --- | --- | --- |
| 1 | Pressure-induced radial velocity | Diabatic heating |
| 2 | Pressure-induced vertical velocity | Momentum forcing |
| 3 | Pressure-induced tangential wind tendency | Momentum forcing-induced radial velocity |
| 4 | Potential temperature-induced radial velocity | Momentum forcing-induced vertical velocity |
| 5 | Potential temperature-induced vertical velocity | Momentum forcing-induced tangential wind tendency |
| 6 | Potential temperature-induced tangential wind tendency | Heating-induced radial velocity |
| 7 | — | Heating-induced vertical velocity |
| 8 | — | Heating-induced tangential wind tendency |

The tangential wind tendencies in these asymmetric outputs represent the contributions of the induced secondary circulations through radial and vertical momentum advection, rather than the direct forcing contributions.

### 2.4 Visualization

| Script | Analysis or visualization |
| --- | --- |
| `Francisco_basefields.py` | Basic atmospheric fields |
| `agradient.py` | Balanced and unbalanced fields |
| `sym_forcings.py` | Axisymmetric forcing fields |
| `revise_4solutions_of_SE.py` | Comparison of balanced and unbalanced circulation solutions |
| `asy_thermodynamicalFields.py` | Asymmetric thermodynamic fields |
| `individual_asyms.py` | Individual asymmetric circulation contributions |
| `planviews.py` | Horizontal views of asymmetric fields and circulation |

Some scripts contain machine-specific paths that must be replaced with local paths. `individual_asyms.py` and `planviews.py` additionally expect NumPy arrays named `u_prs.npy`, `w_prs.npy`, `u_th.npy`, `w_th.npy`, `u_hdia.npy`, `w_hdia.npy`, `u_mts.npy` and `w_mts.npy`. These arrays are not supplied; they can be assembled from the corresponding asymmetric binary output records in azimuthal order, with shape `(41, 101, 360)`.

## 3. Binary data conventions

The Fortran diagnostic outputs use unformatted direct-access binary records. The idealized programs use native byte order; the real-case programs explicitly use big-endian byte order. The plotting scripts assume four-byte floating-point data. A radial-height record is stored with the radial index varying fastest, consistent with Fortran array ordering.

For a real-case radial-height record, a NumPy reader can use:

```python
import numpy as np

fields = np.fromfile("gradientwinds.dat", dtype=">f4")
fields = fields.reshape(-1, 41, 101)
vg = fields[0]
```

For idealized full-field records, use native `np.float32` and shape `(-1, 41, 301)`. Check the byte order of files transferred between platforms.

## 4. Reproducibility and computational notes

- The iterative streamfunction solver may require substantial computational time, particularly for the 1,440 asymmetric solves.
- Preserve the supplied boundary profiles and record the compiler version, compilation flags and any parameter changes when reproducing results.
- The example commands describe the intended workflow; end-to-end execution has not been verified for this archive.

## Citation

If you use this code in your research, please cite the accompanying paper:

Qin, R., and Z. Ma. *An Unbalanced and Asymmetric Sawyer-Eliassen Equation and Its Application in a Tropical Cyclone-like Vortex.*

Publication details, the preprint link and DOI will be added when available.

## License

The source code in this repository is released under the MIT License.
See the [LICENSE](LICENSE) file for details.

The preprocessed WRF data are not covered by this software license
and are available upon request from the corresponding author.

## Contact

For questions, bug reports or suggestions, please open an issue in this repository.

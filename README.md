# Short-Crack Propagation in 3D Polycrystalline Microstructures

<p align="center">
  <strong>A computational framework for fatigue-driven short-crack growth in three-dimensional polycrystals.</strong>
</p>

<p align="center">
  <a href="https://doi.org/10.1061/JENMDT.EMENG-8913"><img src="https://img.shields.io/badge/Journal%20paper-10.1061%2FJENMDT.EMENG--8913-0b5fff?style=flat-square" alt="Journal paper"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-2ea44f?style=flat-square" alt="MIT License"></a>
</p>

<p align="center">
  <a href="#overview">Overview</a> ·
  <a href="#workflow">Workflow</a> ·
  <a href="#software">Software</a> ·
  <a href="#citation">Citation</a>
</p>

---

## Overview

This repository contains the research code accompanying [*Modeling Short-Crack Propagation in 3D Polycrystalline Microstructures through Adaptive Crack Insertion*](https://doi.org/10.1061/JENMDT.EMENG-8913), published in the *Journal of Engineering Mechanics* (2026).

The framework couples crystal-plasticity finite-element modeling (CPFEM) in [Abaqus](https://www.3ds.com/products/simulia/abaqus) with adaptive crack insertion and crack-front propagation through [Zcracks](http://www.zset-software.com/products/z-cracks/). It provides scripts and template inputs for modeling fatigue-driven short-crack growth in three-dimensional polycrystalline microstructures.

| Capability | Included tools |
| :-- | :-- |
| Crack representation | Adaptive crack insertion and local remeshing with Zcracks |
| Mechanics | Abaqus input-deck generation for crystal-plasticity simulations |
| Growth evaluation | ODB-based crack-growth direction and increment calculations |
| Geometry quality | Crack-front smoothing and mesh-quality utilities |
| Analysis | Preprocessing, postprocessing, and visualization helpers |

The open-access article is also available in [`paper/`](paper/xia-oskay-2026-modeling-short-crack-propagation-in-3d-polycrystalline-microstructures-through-adaptive-crack-insertion.pdf).

## Workflow

```text
Template microstructure
        ↓
Adaptive crack insertion and remeshing
        ↓
CPFEM simulation in Abaqus
        ↓
ODB postprocessing and crack-growth evaluation
        ↓
Crack-front smoothing → next growth increment
```

The main entry point is [`source/driver.py`](source/driver.py). From a working copy of `source/`:

1. Configure material, texture, mesh, and crack-insertion settings in `input_clean/`, `mesh_generation/`, and [`source/MeshGeneration/Zcrack_dat_parameters.csv`](source/MeshGeneration/Zcrack_dat_parameters.csv).
2. Run the driver with the Python interpreter provided by the Abaqus installation or cluster environment.
3. The driver creates successive `crackN/` work directories, inserts and remeshes the crack, writes Abaqus input files, submits the tensile simulation, and evaluates growth from the resulting ODB.
4. Review the logs and crack-front files after each increment before starting a long production study.

## Repository map

```text
input_clean/                 Crystal-plasticity material and loading templates
mesh_generation/             Initial geometry and clean mesh templates
source/AccessODB/            Abaqus ODB access and crack-growth calculations
source/CrackGrowAnimation/   Crack-growth visualization utilities
source/MeshGeneration/       Zcracks-based adaptive crack insertion
source/OtherPyFile/          Plotting and data-extraction helpers
source/Postprocessing/       Crack-front growth and smoothing
source/Preprocessing/        Abaqus input and mesh conversion utilities
source/driver.py             End-to-end crack-growth driver
source/run_driver.sh         Cluster launch template
paper/                       Associated publication
```

## Software

This workflow is intended for a research-computing environment.

| Dependency | Role |
| :-- | :-- |
| [Abaqus/Standard](https://www.3ds.com/products/simulia/abaqus) | CPFEM simulation, Abaqus Python, and ODB access |
| [Zcracks / Z-set](http://www.zset-software.com/products/z-cracks/) | Crack insertion, remeshing, and mesh utilities (`Zrun`) |
| Python 3 | NumPy, SciPy, Matplotlib, and Trimesh utilities |
| Fortran compiler | Rebuilds the Abaqus user material in `input_clean/umat.f` |
| Batch scheduler | Launches the provided cluster-script templates |

The exact Abaqus and Zcracks commands depend on the local installation and cluster configuration. The included shell scripts are templates, not portable launchers: update scheduler options, software paths, working directories, and host-specific settings before use.

## Configuration notes

- [`source/AccessODB/Parameters.py`](source/AccessODB/Parameters.py) defines the crystal type, texture file, slip-system labels, loading-cycle count, and crack-driving threshold. The current template is configured for FCC material data and expects `texture.txti` in the active work directory.
- [`source/MeshGeneration/Zcrack_dat_parameters.csv`](source/MeshGeneration/Zcrack_dat_parameters.csv) controls crack insertion and remeshing. The driver expects clean template meshes under `mesh_generation/msh_files_clean/` and the Zcracks environment on `PATH`.
- [`source/Preprocessing/GenerateInput.py`](source/Preprocessing/GenerateInput.py) converts generated geometry into an Abaqus input deck and adds field outputs used in ODB postprocessing.

## Reproducibility

This repository includes the source and template inputs needed to reconstruct the workflow. It does not include commercial software, cluster credentials, or every generated production output. Validate paths and tool versions on the target system before a production campaign.

Generated logs, caches, scheduler files, and simulation outputs are excluded by `.gitignore`.

## Citation

If you use this code, please cite:

```text
Xia, D., and Oskay, C. (2026). Modeling Short-Crack Propagation in 3D
Polycrystalline Microstructures through Adaptive Crack Insertion.
Journal of Engineering Mechanics, 152(8).
https://doi.org/10.1061/JENMDT.EMENG-8913
```

## Acknowledgment

Developed in the Multiscale Computational Mechanics Laboratory at Vanderbilt University.

## License

The code is released under the [MIT License](LICENSE). The included paper remains subject to its own publication and copyright terms.

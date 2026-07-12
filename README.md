# Short-Crack Propagation in 3D Polycrystalline Microstructures

Research code accompanying [*Modeling Short-Crack Propagation in 3D Polycrystalline Microstructures through Adaptive Crack Insertion*](https://doi.org/10.1061/JENMDT.EMENG-8913), published in the *Journal of Engineering Mechanics* (2026).

This workflow couples crystal-plasticity finite-element modeling (CPFEM) in Abaqus with adaptive crack insertion and crack-front propagation through Zcracks. It provides the scripts and template inputs needed to model fatigue-driven short-crack growth in three-dimensional polycrystalline microstructures.

## What this repository provides

- Adaptive crack insertion and local remeshing with Zcracks
- Abaqus input-deck generation for crystal-plasticity simulations
- ODB-based evaluation of crack-growth direction and increment
- Crack-front smoothing and mesh-quality utilities
- Preprocessing, postprocessing, and visualization helpers

The open-access article is also included in [`paper/`](paper/xia-oskay-2026-modeling-short-crack-propagation-in-3d-polycrystalline-microstructures-through-adaptive-crack-insertion.pdf).

## Repository layout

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

## Software requirements

The workflow is designed for a research-computing environment and requires:

- Abaqus/Standard, including the Abaqus Python environment and ODB access
- Zcracks/Zebulon tools (`Zrun` and related mesh utilities)
- Python 3 with NumPy, SciPy, Matplotlib, and Trimesh
- A Fortran compiler compatible with the Abaqus user material, when rebuilding `input_clean/umat.f`
- A batch scheduler such as Sun Grid Engine for the provided cluster scripts

The exact Abaqus and Zcracks commands depend on the installation and cluster configuration.

## Getting started

The main entry point is [`source/driver.py`](source/driver.py). From a working copy of the `source` directory, the intended workflow is:

1. Configure the material, texture, mesh, and crack-insertion parameters in `input_clean/`, `mesh_generation/`, and `source/MeshGeneration/Zcrack_dat_parameters.csv`.
2. Run the driver with the Python interpreter used by the Abaqus installation or cluster environment.
3. The driver creates successive `crackN/` work directories, inserts the crack through Zcracks, generates Abaqus input files, submits the tensile simulation, and evaluates crack growth from the resulting ODB.
4. Inspect the generated logs and crack-front files after each growth increment before launching a long production study.

The supplied shell scripts are templates, not portable launchers. Update scheduler options, Abaqus paths, Python paths, working directories, and the host name before use. Several scripts contain paths specific to the original Vanderbilt University HPC environment.

## Important configuration

`source/AccessODB/Parameters.py` controls the crystal type, texture file, slip-system labels, loading-cycle count, and crack-driving threshold. The current template is configured for FCC material data and expects `texture.txti` in the active work directory.

`source/MeshGeneration/Zcrack_dat_parameters.csv` controls adaptive crack insertion and remeshing parameters. The mesh-generation driver expects the clean template mesh under `mesh_generation/msh_files_clean/` and the Zcracks executable environment to be available on `PATH`.

`source/Preprocessing/GenerateInput.py` converts the generated geometry into an Abaqus input deck and adds the field outputs used by the ODB postprocessing scripts.

## Reproducibility notes

This is a research workflow tied to commercial software, external meshing tools, cluster scheduling, and large generated simulation files. The repository contains the source and template inputs needed to reconstruct the workflow, but it does not include Abaqus, Zcracks, cluster credentials, or every generated production output. Validate paths and tool versions on the target system before running a production campaign.

Generated logs, caches, scheduler files, and simulation outputs are excluded by `.gitignore`.

## Citation

If you use this code, please cite the associated paper:

```text
Xia, D., and Oskay, C. (2026). Modeling Short-Crack Propagation in 3D
Polycrystalline Microstructures through Adaptive Crack Insertion.
Journal of Engineering Mechanics, 152(8).
https://doi.org/10.1061/JENMDT.EMENG-8913
```

## Acknowledgment

This work was developed in the Multiscale Computational Mechanics Laboratory at Vanderbilt University.

## License

The code is released under the [MIT License](LICENSE). The included paper remains subject to its own publication and copyright terms.

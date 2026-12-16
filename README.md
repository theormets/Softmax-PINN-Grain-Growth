## Download the complete reproducibility archive

This GitHub repository contains MATLAB source codes,
numerical results, selected publication artwork and
verification documentation.

The complete research archive is distributed separately
through GitHub Releases:

https://github.com/theormets/Softmax-PINN-Grain-Growth/releases

The complete archive contains:

- 37 trained neural networks
- 1480 network checkpoints
- 156 adaptive candidate pools
- Finite-difference reference datasets
- Isotropic and anisotropic computational records

Download and extract the release archive before executing
the complete computational workflow or MATLAB smoke test.

The full dataset is not stored directly in the Git repository.


# Softmax-constrained physics-informed neural networks
## Multiphase grain growth: Global kinetics and local triple-junction accuracy

### Authors

Sankarganesh P. and P. G. Kubendran Amos
National Institute of Technology Tiruchirappalli, India.

### Package version

Final manuscript reproducibility package, Version 3.

### Computational environment

- MATLAB R2025a Update 1
- Deep Learning Toolbox
- Parallel Computing Toolbox
- Compatible NVIDIA GPU for training
- Python 3 for archive integrity verification

### Scientific scope

The study investigates global and local prediction accuracy
in physics-informed multiphase grain-growth simulations
using a normalization-induced Allen-Cahn formulation.

Three physical benchmarks are considered:

1. Isotropic circular three-grain configuration.
2. Isotropic elliptical three-grain configuration.
3. Anisotropic circular three-grain configuration.

The anisotropic formulation uses regularized fourfold
inclination-dependent gradient energy and variational fluxes.

A separate area-constrained binary Wulff relaxation assesses
consistency with the intended interfacial-energy anisotropy.

### Directory structure

- 03_Verified_Scripts: MATLAB computational source codes.
- 04_Additional_Experiments: reference data and trained networks.
- 05_Results: numerical results and verification records.
- 06_Figures: artwork and figure source records.
- Documentation: historical audits and portability records.
- FILE_MANIFEST.csv: file sizes and SHA-256 checksums.

The selected manuscript artwork is located in:

    06_Figures/Final_Manuscript_Artwork

### Expected experimental inventory

- 19 isotropic circular networks.
- 9 isotropic elliptical networks.
- 9 anisotropic circular networks.
- 37 final trained networks.
- 27 primary matched static networks.
- 10 additional experimental networks.
- 1480 archived network checkpoints.
- 156 adaptive candidate pools.
- 12 main manuscript figures.
- 7 supplementary figures.

The final package inventory has been verified:
37 final networks, 1480 archived network checkpoints
and 156 adaptive candidate pools.

### MATLAB setup

Set the current folder to the extracted package root:

    addpath(fullfile(pwd,'03_Verified_Scripts'));

The portable_readtable helper supports relative resolution
of the original circular model paths.

Some scripts retain historical directory selections and may
require path adaptation for execution on another workstation.

### Circular FDM reference

    B07_3_Thin_Interface_FDM
    B07_5_Thin_Interface_Convergence

### Circular PINN training

Baseline configuration:

    B08Mode='full';
    B08T=5;
    B08_1_Thin_NAC_PINN_Training

Additional training:

    B08_2f_TJ_Adaptive_Full
    B08_3_Long_Horizon_T10
    B08_4_Long_Horizon_T20
    B09_1_MultiSeed_T5
    B09_2_Softmax_Ablation

### Circular verification

    B08_2c_Checkpoint_Audit
    B10_1_Final_Inventory
    B10_2_Independent_Reevaluation
    B10_3_Consolidated_Tables
    B10_4_Adaptive_Collocation_Audit
    B10_5_Final_Physical_Validation

### Elliptical benchmark

    E01_Master_Elliptical_Benchmark
    E01_2_MultiSeed_Elliptical
    E01_3_Independent_Verification
    E01_5_6_Comparison_Figures

### Additional isotropic analyses

    E02_Master_Supplementary_Analyses

### Anisotropic formulation and validation

The following scripts document the anisotropic workflow:

    E03_1_Anisotropy_Wulff
    E03_2_Wulff_FDM_Validation
    E03_3_Anisotropic_ThreeGrain_FDM
    E03_4_5_Anisotropic_PINN_Master
    E03_5b_MultiSeed_Anisotropic
    E03_6_9_Final_Audit

The corresponding experiment records are located in:

    04_Additional_Experiments/E03_Anisotropic_GB

Final numerical audit records are located in:

    05_Results/E03_Final

The anisotropic training records include all three prescribed
initialization seeds, including the incorrect-sign kinetic
realization. Unsuccessful realizations are retained.

### Final publication artwork

The selected artwork is documented in:

    06_Figures/Final_Manuscript_Artwork/Artwork_Manifest.csv

The archive contains the figure-generation MATLAB scripts,
including the original C-series scripts and the later
M02, M03_5 and M04_6 publication scripts.

The final architecture schematic was generated using MATLAB.
It is a conceptual illustration, not a simulation result.

Artwork checksums have been compared against the selected
local source files. Exact correspondence with the submitted
manuscript artwork should also be confirmed.

### Reproducibility limitations

The original timestamped experiment directories are retained.

Historical development scripts may depend on additional
original files. In particular, B01 depends on training.mat,
which is not included. Its smooth initialization datasets
needed by the final workflow are supplied.

Run training scripts individually when retraining is required.
Newly generated outputs may require updating downstream
input directory selections.

Some plotting scripts use rounded reported values.
Full-precision numerical records are retained.

Saved checkpoints do not contain the complete optimizer
state necessary for exact training resumption.

GPU retraining is not guaranteed to be bitwise identical
across different computational environments.

Historical absolute paths are preserved for provenance.

The original isotropic package passed a MATLAB smoke test
covering 28 final networks and both isotropic reference
datasets.

The updated final package passed a MATLAB smoke test
using R2025a Update 1 from a temporary working directory.

Verified results:

- 37/37 final networks loaded successfully.
- 37/37 networks produced finite CPU inference outputs.
- 35/35 hard-constrained networks contain embedded Softmax.
- 2/2 soft-constrained networks passed finite-output checks.
- Maximum sampled hard partition error: 1.341905e-07.
- 19/19 circular model inventory paths resolved locally.
- 1480/1480 network checkpoint files present.
- 156/156 adaptive candidate-pool files present.
- Four principal reference datasets loaded successfully.
- Zero network issues.

The diagnostic inference test used five input points.
It establishes archive usability for sampled inference,
not full-domain accuracy or independent reproduction
of all numerical experiments.

Full script portability on a separate computer has
not been established.

No independent full retraining is claimed during packaging.

### Funding

Anusandhan National Research Foundation (ANRF)
Grant: ANRF/ARG/2025/000213/ENS.

### Availability and licensing

Local research archive prepared for manuscript submission.

Public distribution and licensing require author approval.
A repository DOI will be provided when the approved
archive is publicly available.


### Running the final smoke test

Set the PINN_PACKAGE environment variable to the absolute
path of the extracted package directory.

In MATLAB, run:

    run(fullfile(getenv('PINN_PACKAGE'), ...
        'Documentation', ...
        'M05_9c_5b2_Final_Smoke_Test.m'));

This test does not retrain networks or run FDM simulations.

The corresponding successful verification log is included
in the Documentation directory.


### Version 3 artwork correction

The selected supplementary Figure S6 contains the
training-convergence results.

Its original PNG, MATLAB figure and PDF source records
are retained in the archive.

The artwork manifest records source paths relative to
the original 10_Final_Manuscript/02_Figures directory.

This packaging correction does not modify any trained
network, checkpoint, numerical result or FDM reference.

All previous MATLAB loading and sampled inference
verification results remain applicable to the unchanged
computational records.

Exact correspondence of every selected artwork image
with the final Overleaf source remains to be confirmed.

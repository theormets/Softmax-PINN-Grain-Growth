from pathlib import Path
import csv
import hashlib
from collections import Counter

base = Path(__file__).resolve().parents[1]
pkg = base / "11_Reproducibility_Package_Final"

assert pkg.is_dir(), "Final package not found"

old = pkg / "Documentation/README_Isotropic_Archive.md"
assert old.is_file(), "Historical README not found"

print("===== FINAL DOCUMENTATION UPDATE =====")

readme = """# Softmax-constrained physics-informed neural networks
## Multiphase grain growth: Global kinetics and local triple-junction accuracy

### Authors

Sankarganesh P. and P. G. Kubendran Amos
National Institute of Technology Tiruchirappalli, India.

### Package version

Final manuscript reproducibility package, Version 2.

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

The network and checkpoint counts are based on the original
experiment audits. Final package-level verification is
documented separately when completed.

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
datasets. A separate final-package portability verification
is required for the complete 37-network archive.

No independent full retraining is claimed during packaging.

### Funding

Anusandhan National Research Foundation (ANRF)
Grant: ANRF/ARG/2025/000213/ENS.

### Availability and licensing

Local research archive prepared for manuscript submission.

Public distribution and licensing require author approval.
A repository DOI will be provided when the approved
archive is publicly available.
"""

(pkg / "README.md").write_text(
    readme, encoding="utf-8"
)

print("README updated: PASS")

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(
            lambda: f.read(1024 * 1024), b""
        ):
            h.update(block)
    return h.hexdigest()

print("\n===== GENERATING FILE MANIFEST =====")

manifest = pkg / "FILE_MANIFEST.csv"

files = sorted(
    p for p in pkg.rglob("*")
    if p.is_file() and p != manifest
)

counts = Counter()
total_bytes = 0

with manifest.open(
    "w", newline="", encoding="utf-8"
) as f:

    writer = csv.writer(f)

    writer.writerow([
        "RelativePath",
        "SizeBytes",
        "SHA256"
    ])

    for path in files:

        relative = path.relative_to(pkg).as_posix()
        size = path.stat().st_size

        writer.writerow([
            relative,
            size,
            sha256(path)
        ])

        total_bytes += size
        counts[path.suffix.lower()] += 1

print("\n===== FILE INVENTORY =====")

for ext, count in sorted(counts.items()):
    print(f"{ext or '[no extension]'}: {count}")

print(f"\nTotal files indexed: {len(files)}")
print(f"Total indexed size: {total_bytes/1024**2:.2f} MiB")

print("\nREADME:", pkg / "README.md")
print("Manifest:", manifest)

print("\n===== DOCUMENTATION UPDATE PASSED =====")

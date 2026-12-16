from pathlib import Path
import hashlib
import csv
import zipfile

pkg = Path(__file__).resolve().parents[1]
root = pkg.parent
docs = pkg / "Documentation"
a = pkg / "04_Additional_Experiments"

print("===== 1. VERIFY EXISTING SMOKE TEST =====")

report = docs / "MATLAB_Smoke_Test.txt"

assert report.is_file(), "Smoke test report missing"
assert "MATLAB SMOKE TEST PASSED" in report.read_text()

print("PASS: Existing MATLAB verification confirmed.")

print("\n===== 2. VERIFY INVENTORY =====")

checks = {
    "Final networks": (
        len(list(a.rglob("*_Final.mat"))), 28
    ),
    "Network checkpoints": (
        len([
            p for p in a.rglob("*_epoch_*.mat")
            if not p.name.startswith("AdaptivePool")
        ]), 1120
    ),
    "Adaptive candidate pools": (
        len(list(a.rglob("AdaptivePool_epoch_*.mat"))), 156
    ),
    "Publication artwork": (
        len(list(
            (pkg / "06_Figures" / "Final").glob("*.png")
        )), 19
    )
}

for name, (actual, expected) in checks.items():
    assert actual == expected, (name, actual, expected)
    print(f"PASS: {name}: {actual}/{expected}")

print("\n===== 3. CREATE README =====")

readme = """# Softmax-constrained physics-informed neural networks
## Multiphase grain growth: Global kinetics and local triple-junction accuracy

### Authors

Sankarganesh P. and P. G. Kubendran Amos
National Institute of Technology Tiruchirappalli, India.

### Computational environment

- MATLAB R2025a Update 1
- Deep Learning Toolbox
- Parallel Computing Toolbox
- Compatible NVIDIA GPU for training
- Python 3 for archive verification

### Directory structure

- 03_Verified_Scripts: MATLAB source codes
- 04_Additional_Experiments: reference data and trained networks
- 05_Results: verified numerical results
- 06_Figures: publication artwork and source records
- Documentation: audit reports and portability records

### Experimental inventory

- 19 circular trained networks
- 9 elliptical trained networks
- 1120 network checkpoints
- 156 adaptive candidate pools
- 19 publication figures

### MATLAB setup

Set the current folder to the extracted package root:

    addpath(fullfile(pwd,'03_Verified_Scripts'));

The portable_readtable helper resolves circular model paths
relative to the extracted package.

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

### Supplementary analyses

    E02_Master_Supplementary_Analyses

### Publication figures

    C01_1_Physical_Configuration_v6
    C01_3_Collocation_Strategies_v3
    C03_2_1_FDM_Convergence_v3
    C03_2_2_Microstructure_ErrorMaps_v4
    C03_2_3_Global_Kinetics_v2
    C03_2_4_Triple_Junction
    C03_2_5_CrossGeometry
    C03_2_6_Regional_Errors
    C03_2_7_Softmax_Ablation
    C03_2_8_Long_Horizon
    C03_2_9_Adaptive_Failure_v4
    C01_Master_Publication_Figures_v3_1

### Reproducibility limitations

The package retains original timestamped experiment directories.
Run scripts individually. Newly generated outputs may require
updating downstream input directory selections.

Historical development scripts may require additional original
research files. In particular, B01 depends on training.mat,
which is not included. Its smooth initialization datasets
needed by the final workflow are supplied.

Some plotting scripts use rounded reported values.
Full-precision numerical results are also retained.

Saved checkpoints do not contain the full optimizer state
necessary for exact training resumption.

GPU retraining is not guaranteed to be bitwise identical
across different computational environments.

The final architecture schematic was created separately
with AI assistance. It is not a numerical simulation result.

Historical absolute paths are preserved for provenance.

The MATLAB smoke test verified all 28 final network files,
both reference datasets and all 19 circular model paths.
GPU execution and complete independent retraining were
not performed during this packaging test.

### Funding

Anusandhan National Research Foundation (ANRF)
Grant: ANRF/ARG/2025/000213/ENS.

### Availability

Local research archive prepared for manuscript submission.
Public distribution and licensing require author approval.
"""

(pkg / "README.md").write_text(readme)
print("PASS: README created.")

print("\n===== 4. GENERATE SHA256 MANIFEST =====")

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()

manifest = pkg / "FILE_MANIFEST.csv"

files = sorted(
    p for p in pkg.rglob("*")
    if p.is_file() and p != manifest
)

with manifest.open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["RelativePath", "Bytes", "SHA256"])

    for p in files:
        writer.writerow([
            p.relative_to(pkg).as_posix(),
            p.stat().st_size,
            sha256(p)
        ])

print("PASS: Files recorded:", len(files))

print("\n===== 5. CREATE FINAL ZIP =====")

out = root / "08_Submission"
out.mkdir(exist_ok=True)

archive = out / "AC_PINN_2026_Reproducibility_Package.zip"
temporary = out / "AC_PINN_2026_Reproducibility_Package.tmp.zip"

assert not archive.exists(), "Final ZIP already exists"
assert not temporary.exists(), "Temporary ZIP already exists"

with zipfile.ZipFile(
    temporary, "x",
    compression=zipfile.ZIP_DEFLATED,
    compresslevel=1,
    allowZip64=True
) as z:

    for p in sorted(pkg.rglob("*")):
        if p.is_file():
            z.write(p, p.relative_to(root))

print("\n===== 6. VERIFY ZIP INTEGRITY =====")

with zipfile.ZipFile(temporary, "r") as z:
    bad = z.testzip()
    assert bad is None, f"Corrupted file: {bad}"
    print("PASS: ZIP integrity")
    print("Archived files:", len(z.namelist()))

temporary.rename(archive)

checksum = sha256(archive)

(out / (archive.name + ".sha256")).write_text(
    f"{checksum}  {archive.name}\n"
)

print("\n===== FINAL PACKAGE DETAILS =====")
print("Archive:", archive)
print(f"Size: {archive.stat().st_size / 1024**2:.2f} MiB")
print("SHA256:", checksum)

print("\n========================================")
print("REPRODUCIBILITY ARCHIVE COMPLETED")
print("========================================")

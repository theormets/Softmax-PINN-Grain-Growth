from pathlib import Path
import csv
import hashlib
from collections import Counter

base = Path(__file__).resolve().parents[1]
pkg = base / "11_Reproducibility_Package_Final"
manifest = pkg / "FILE_MANIFEST.csv"

assert pkg.is_dir()
assert manifest.is_file()

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(
            lambda: f.read(1024 * 1024), b""
        ):
            h.update(block)
    return h.hexdigest()

print("===== FINAL PACKAGE INTEGRITY AUDIT =====")

with manifest.open(encoding="utf-8") as f:
    records = list(csv.DictReader(f))

errors = []
indexed = set()
passed = 0

print("\n===== 1. FILE CHECKSUM VERIFICATION =====")

for row in records:

    relative = row["RelativePath"]
    path = pkg / relative

    if relative in indexed:
        errors.append(f"Duplicate manifest entry: {relative}")
        continue

    indexed.add(relative)

    if not path.is_file():
        errors.append(f"Missing: {relative}")
        continue

    if path.stat().st_size != int(row["SizeBytes"]):
        errors.append(f"Size mismatch: {relative}")
        continue

    if sha256(path) != row["SHA256"]:
        errors.append(f"Checksum mismatch: {relative}")
        continue

    passed += 1

print(f"Indexed files: {len(records)}")
print(f"Verified files: {passed}/{len(records)}")

print("\n===== 2. UNINDEXED FILE CHECK =====")

actual = {
    p.relative_to(pkg).as_posix()
    for p in pkg.rglob("*")
    if p.is_file() and p != manifest
}

extra = sorted(actual - indexed)
missing = sorted(indexed - actual)

print(f"Unindexed files: {len(extra)}")
print(f"Missing indexed files: {len(missing)}")

errors.extend(f"Unindexed: {p}" for p in extra)
errors.extend(f"Missing: {p}" for p in missing)

print("\n===== 3. SYMBOLIC LINK CHECK =====")

links = [
    p for p in pkg.rglob("*")
    if p.is_symlink()
]

print(f"Symbolic links: {len(links)}")

for path in links:
    print(path.relative_to(pkg), "->", path.resolve())
    errors.append(f"Symbolic link requires review: {path}")

print("\n===== 4. PUBLICATION ARTWORK =====")

art = pkg / "06_Figures/Final_Manuscript_Artwork"

with (art / "Artwork_Manifest.csv").open() as f:
    artwork = list(csv.DictReader(f))

art_passed = 0
figure_ids = set()

for row in artwork:

    number = row["Figure"]

    if number in figure_ids:
        errors.append(f"Duplicate figure: {number}")
        continue

    figure_ids.add(number)

    group = (
        "Supplementary"
        if number.startswith("FigS")
        else "Main"
    )

    path = art / group / row["File"]

    if path.is_file() and sha256(path) == row["SHA256"]:
        art_passed += 1
    else:
        errors.append(f"Artwork mismatch: {number}")

expected_figures = (
    {f"Fig{i:02d}" for i in range(1, 13)}
    | {f"FigS{i:02d}" for i in range(1, 8)}
)

if figure_ids != expected_figures:
    errors.append("Publication figure inventory mismatch")

print(f"Artwork verified: {art_passed}/19")

print("\n===== 5. ANISOTROPIC SCRIPT CHECK =====")

scripts = [
    "E03_1_Anisotropy_Wulff.m",
    "E03_2_Wulff_FDM_Validation.m",
    "E03_3_Anisotropic_ThreeGrain_FDM.m",
    "E03_4_5_Anisotropic_PINN_Master.m",
    "E03_5b_MultiSeed_Anisotropic.m",
    "E03_6_9_Final_Audit.m"
]

script_passed = 0

for name in scripts:

    path = pkg / "03_Verified_Scripts" / name

    if path.is_file():
        print(f"PASS: {name}")
        script_passed += 1
    else:
        errors.append(f"Missing script: {name}")

print(f"Anisotropic scripts: {script_passed}/6")

print("\n===== 6. ANISOTROPIC DATA INVENTORY =====")

ani = (
    pkg / "04_Additional_Experiments"
    / "E03_Anisotropic_GB"
)

for folder in sorted(ani.iterdir()):

    if not folder.is_dir():
        continue

    mats = sorted(folder.rglob("*.mat"))

    print(f"\n{folder.name}")
    print(f"MAT files: {len(mats)}")

    counts = Counter(p.parent.name for p in mats)

    for name, count in sorted(counts.items()):
        print(f"  {name}: {count}")

    print("Sample MAT filenames:")

    for path in mats[:5]:
        print(" ", path.relative_to(folder))

print("\n===== 7. FINAL INTEGRITY SUMMARY =====")

print(f"File verification: {passed}/{len(records)}")
print(f"Artwork verification: {art_passed}/19")
print(f"Anisotropic scripts: {script_passed}/6")
print(f"Total issues: {len(errors)}")

if errors:
    for error in errors:
        print("FAIL:", error)

    raise SystemExit("PACKAGE INTEGRITY AUDIT FAILED")

print("===== PACKAGE INTEGRITY AUDIT PASSED =====")

from pathlib import Path
from collections import Counter
import re
import shutil

base = Path(__file__).resolve().parents[1]
pkg = base / "11_Reproducibility_Package_Final"
data = pkg / "04_Additional_Experiments"
scripts = pkg / "03_Verified_Scripts"

assert data.is_dir()
assert scripts.is_dir()

print("===== FINAL NETWORK INVENTORY =====")

mats = sorted(data.rglob("*.mat"))

print(f"Total MAT files: {len(mats)}")

print("\n===== 1. FINAL NETWORK CANDIDATES =====")

finals = [
    p for p in mats
    if re.search(r"final", p.stem, re.I)
]

for p in finals:
    print(p.relative_to(pkg))

print(f"\nFinal MAT candidates: {len(finals)}")

print("\n===== 2. CHECKPOINT FILENAME PATTERNS =====")

checkpoints = [
    p for p in mats
    if re.search(
        r"checkpoint|ckpt|epoch|iter|step",
        p.stem, re.I
    )
]

print(f"Checkpoint candidates: {len(checkpoints)}")

patterns = Counter(
    re.sub(r"\d+", "#", p.name)
    for p in checkpoints
)

for name, count in sorted(patterns.items()):
    print(f"{name}: {count}")

print("\n===== 3. ANISOTROPIC FINAL NETWORKS =====")

ani = data / "E03_Anisotropic_GB"

ani_finals = sorted(ani.rglob("*Final.mat"))

for p in ani_finals:
    print(p.relative_to(pkg))

print(f"Anisotropic final candidates: {len(ani_finals)}")

print("\n===== 4. ANISOTROPIC SEED INVENTORY =====")

for seed in (2026, 2027, 2028):

    folders = sorted(
        ani.rglob(f"seed_{seed}")
    )

    for folder in folders:

        files = list(folder.rglob("*.mat"))

        print(f"\nSeed: {seed}")
        print(f"MAT files: {len(files)}")

        patterns = Counter(
            re.sub(r"\d+", "#", p.name)
            for p in files
        )

        for name, count in sorted(
            patterns.items()
        ):
            print(f"  {name}: {count}")

print("\n===== 5. ADAPTIVE CANDIDATE POOLS =====")

pools = [
    p for p in mats
    if re.search(r"candidate|pool", p.stem, re.I)
]

print(f"Candidate-pool MAT files: {len(pools)}")

for p in pools[:10]:
    print(p.relative_to(pkg))

print("\n===== 6. ABSOLUTE PATH DEPENDENCIES =====")

for script in sorted(scripts.glob("E03*.m")):

    print(f"\n--- {script.name} ---")

    lines = script.read_text(
        errors="replace"
    ).splitlines()

    hits = [
        (i, line.strip())
        for i, line in enumerate(lines, 1)
        if re.search(
            r"/data/|/home/|[A-Za-z]:\\",
            line
        )
    ]

    if not hits:
        print("No explicit absolute paths detected")
    else:
        for i, line in hits:
            print(f"Line {i}: {line}")

print("\n===== 7. EXISTING PORTABILITY UTILITIES =====")

for p in sorted(pkg.rglob("*")):

    if p.is_file() and re.search(
        r"smoke|portab",
        p.name, re.I
    ):
        print(p.relative_to(pkg))

print("\n===== 8. MATLAB EXECUTABLE =====")

print(shutil.which("matlab") or "Not found in PATH")

print("\n===== NETWORK INVENTORY COMPLETED =====")

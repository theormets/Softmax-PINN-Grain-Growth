from pathlib import Path
from collections import Counter
import csv
import re

pkg = Path(__file__).resolve().parents[1]

folders = [
    pkg / "03_Verified_Scripts",
    pkg / "04_Additional_Experiments",
    pkg / "05_Results",
    pkg / "06_Figures"
]

pattern = re.compile(r"/data/|/home/|/mnt/|[A-Za-z]:\\\\")

records = []
counts = Counter()

print("===== ABSOLUTE PATH AUDIT =====")

for folder in folders:

    for p in sorted(folder.rglob("*")):

        if not p.is_file():
            continue

        if p.suffix.lower() not in {
            ".m", ".csv", ".txt", ".json", ".md"
        }:
            continue

        lines = p.read_text(
            encoding="utf-8",
            errors="replace"
        ).splitlines()

        hits = []

        for n, line in enumerate(lines, 1):

            if pattern.search(line):

                hits.append((n, line.strip()))

                records.append({
                    "File": str(p.relative_to(pkg)),
                    "Line": n,
                    "Extension": p.suffix.lower(),
                    "Content": line.strip()
                })

        if hits:

            counts[p.suffix.lower()] += 1

            print(
                f"\n{p.relative_to(pkg)}"
                f" | Matching lines: {len(hits)}"
            )

            limit = 20 if p.suffix == ".m" else 2

            for n, line in hits[:limit]:
                print(f"  {n}: {line[:300]}")

print("\n===== MATLAB ROOT DEFINITIONS =====")

for p in sorted(
    (pkg / "03_Verified_Scripts").glob("*.m")
):

    lines = p.read_text(
        encoding="utf-8",
        errors="replace"
    ).splitlines()

    print(f"\n{p.name}")

    for n, line in enumerate(lines[:25], 1):

        if re.search(
            r"\b(root|work|w)\s*=|"
            r"mfilename|training\.mat",
            line
        ):
            print(f"  {n}: {line.strip()}")

out = pkg / "Documentation" / "Absolute_Path_Audit.csv"

with out.open("w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=[
            "File", "Line",
            "Extension", "Content"
        ]
    )

    writer.writeheader()
    writer.writerows(records)

print("\n===== SUMMARY =====")

for ext, n in sorted(counts.items()):
    print(f"{ext}: {n} affected files")

print("Total matching lines:", len(records))
print("Audit saved:", out)

print("\n===== PATH AUDIT COMPLETED =====")

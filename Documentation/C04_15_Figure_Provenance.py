from pathlib import Path
from collections import defaultdict
import hashlib
import shutil
import csv

root = Path(__file__).resolve().parents[2]
pkg = root / "09_Reproducibility_Package"

source = root / "06_Figures"
final = pkg / "06_Figures" / "Final"
destination = pkg / "06_Figures" / "Source_Records"

assert source.is_dir()
assert final.is_dir()

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

artwork = sorted(final.glob("*.png"))
assert len(artwork) == 19, "Expected 19 manuscript figures"

print("===== INDEXING ORIGINAL FIGURES =====")

index = defaultdict(list)

for p in sorted(source.rglob("*.png")):
    if p.is_file():
        index[p.stat().st_size].append(p)

destination.mkdir(exist_ok=True)

records = []
copied = set()

print("\n===== FIGURE PROVENANCE CHECK =====")

for p in artwork:

    digest = sha256(p)
    matches = []

    for q in index[p.stat().st_size]:
        if sha256(q) == digest:
            matches.append(q)

    # Exclude the older consolidated Final folder
    # when selecting figure-generation records.
    generated = [
        q for q in matches
        if "Final" not in q.relative_to(source).parts
    ]

    status = (
        "EXACT_GENERATION_MATCH" if generated
        else "EXACT_ARCHIVE_MATCH" if matches
        else "UNMATCHED"
    )

    print(f"{p.name}: {status}")

    for q in generated:

        print("  ", q.relative_to(root))

        for f in sorted(q.parent.iterdir()):

            if not f.is_file():
                continue

            if f.suffix.lower() not in {
                ".csv", ".txt", ".fig", ".pdf"
            }:
                continue

            rel = f.relative_to(source)
            target = destination / rel

            if target in copied:
                continue

            target.parent.mkdir(
                parents=True, exist_ok=True
            )

            if not target.exists():
                shutil.copy2(f, target)

            copied.add(target)

    records.append({
        "Figure": p.name,
        "SHA256": digest,
        "Bytes": p.stat().st_size,
        "Status": status,
        "OriginalMatches": "; ".join(
            str(q.relative_to(root)) for q in matches
        )
    })

manifest = pkg / "Documentation" / "Figure_Provenance.csv"

with manifest.open("w", newline="") as f:
    writer = csv.DictWriter(
        f, fieldnames=list(records[0])
    )
    writer.writeheader()
    writer.writerows(records)

print("\n===== PROVENANCE SUMMARY =====")

for status in [
    "EXACT_GENERATION_MATCH",
    "EXACT_ARCHIVE_MATCH",
    "UNMATCHED"
]:
    count = sum(r["Status"] == status for r in records)
    print(f"{status}: {count}")

print("Copied source records:", len(copied))
print("Manifest:", manifest)

print("\n===== FIGURE PROVENANCE AUDIT COMPLETED =====")

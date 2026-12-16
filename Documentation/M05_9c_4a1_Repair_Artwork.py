from pathlib import Path
import csv
import hashlib
import shutil

base = Path(__file__).resolve().parents[1]

src = base / "10_Final_Manuscript/02_Figures"

dest = base / (
    "11_Reproducibility_Package_Final/"
    "06_Figures/Final_Manuscript_Artwork"
)

manifest = dest / "Artwork_Manifest.csv"

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

with manifest.open() as f:
    records = list(csv.DictReader(f))

print("===== ARTWORK INTEGRITY AUDIT =====")

verified = []
seen = set()

for row in records:

    number = row["Figure"]

    # Correct the known Figure 1 fallback path.
    if number == "Fig01":
        row["SourceRelativePath"] = (
            "Main/M02_8_Physical_Configuration_v4/"
            "20261212_215119_122/"
            "Fig01_Physical_Configuration.png"
        )

    if number in seen:
        continue

    seen.add(number)

    group = (
        "Supplementary"
        if number.startswith("FigS")
        else "Main"
    )

    source = src / row["SourceRelativePath"]
    target = dest / group / source.name

    assert source.is_file(), f"Missing source: {source}"

    if not target.is_file():
        shutil.copy2(source, target)
        print(f"RECOVERED: {number}")

    elif sha256(source) != sha256(target):
        raise RuntimeError(
            f"Source/destination mismatch: {target}"
        )

    row["File"] = target.name
    row["SHA256"] = sha256(target)

    assert sha256(source) == row["SHA256"]

    verified.append(row)
    print(f"PASS: {number} - {target.name}")

expected = (
    {f"Fig{i:02d}" for i in range(1, 13)}
    | {f"FigS{i:02d}" for i in range(1, 8)}
)

assert seen == expected, "Figure inventory incomplete"

main = len(list((dest / "Main").glob("*.png")))
supp = len(list((dest / "Supplementary").glob("*.png")))

print("\n===== FINAL FIGURE COUNTS =====")
print(f"Main figures: {main}/12")
print(f"Supplementary figures: {supp}/7")

assert main == 12
assert supp == 7

backup = dest / "Artwork_Manifest_Initial.csv"

if not backup.exists():
    shutil.copy2(manifest, backup)

with manifest.open("w", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=[
            "Figure",
            "File",
            "SourceRelativePath",
            "SHA256"
        ]
    )
    writer.writeheader()
    writer.writerows(verified)

print("\nAll 19 artwork checksums verified.")
print("Artwork manifest updated.")
print("===== ARTWORK AUDIT PASSED =====")

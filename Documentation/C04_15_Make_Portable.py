from pathlib import Path
import csv
import re
import shutil
import hashlib

pkg = Path(__file__).resolve().parents[1]
original = pkg.parent
scripts = pkg / "03_Verified_Scripts"
docs = pkg / "Documentation"

backup = docs / "Original_Path_Records"

assert pkg.name == "09_Reproducibility_Package"
assert scripts.is_dir()
assert not backup.exists(), "Portability step already attempted"

old_root = str(original)

changes = []

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

# -------------------------------------------------
# 1. Prepare portable model inventory
# -------------------------------------------------

inventory = (
    pkg / "05_Results"
    / "B10_1_Final_Inventory"
    / "20261205_151456_064"
    / "Model_Inventory.csv"
)

with inventory.open(newline="") as f:
    reader = csv.DictReader(f)
    fields = reader.fieldnames
    rows = list(reader)

assert len(rows) == 19
assert "FinalPath" in fields

for row in rows:
    p = Path(row["FinalPath"])
    rel = p.relative_to(original)

    assert (pkg / rel).is_file(), str(rel)

    row["FinalPath"] = rel.as_posix()

print("All 19 circular model paths resolved.")

# -------------------------------------------------
# 2. Prepare portable MATLAB root definitions
# -------------------------------------------------

root_scripts = [
    "C03_2_1_FDM_Convergence_v3.m",
    "C03_2_7_Softmax_Ablation.m",
    "C03_2_8_Long_Horizon.m"
]

updates = {}

for name in root_scripts:
    p = scripts / name
    text = p.read_text()

    old = "'" + old_root + "'"

    assert text.count(old) == 1, name

    text = text.replace(
        old,
        "fileparts(fileparts(mfilename('fullpath')))"
    )

    updates[p] = text

# -------------------------------------------------
# 3. Identify model inventory consumers
# -------------------------------------------------

consumers = []

for p in sorted(scripts.glob("*.m")):

    text = updates.get(p, p.read_text())

    if "Model_Inventory.csv" not in text:
        continue

    new, n = re.subn(
        r"\breadtable\s*\(",
        "portable_readtable(",
        text
    )

    if n:
        updates[p] = new
        consumers.append(p.name)

assert consumers, "No inventory consumers identified"

helper = scripts / "portable_readtable.m"

assert not helper.exists()

# -------------------------------------------------
# 4. Create backups before modification
# -------------------------------------------------

backup.mkdir()

for p in [inventory, *updates.keys()]:

    target = backup / p.relative_to(pkg)
    target.parent.mkdir(parents=True, exist_ok=True)

    shutil.copy2(p, target)

# -------------------------------------------------
# 5. Save portable inventory
# -------------------------------------------------

before = digest(inventory)

with inventory.open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    writer.writerows(rows)

changes.append([
    str(inventory.relative_to(pkg)),
    "19 package-relative model paths",
    before,
    digest(inventory)
])

# -------------------------------------------------
# 6. Write portable MATLAB helper
# -------------------------------------------------

helper.write_text(
"""function T = portable_readtable(varargin)
% Resolve packaged model inventory paths.
% Other readtable operations are unchanged.

T = readtable(varargin{:});

if ~ismember('FinalPath', T.Properties.VariableNames)
    return
end

pkg = fileparts(fileparts(mfilename('fullpath')));
paths = string(T.FinalPath);

for k = 1:numel(paths)

    p = replace(paths(k), char(92), '/');

    marker = '04_Additional_Experiments/';
    idx = strfind(char(p), marker);

    assert(~isempty(idx), ...
        'Unrecognized model inventory path: %s', char(p));

    rel = extractAfter(p, idx(end)-1);
    parts = split(rel, '/');

    candidate = fullfile(pkg, parts{:});

    assert(isfile(candidate), ...
        'Missing packaged model: %s', char(candidate));

    paths(k) = string(candidate);

end

T.FinalPath = paths;

end
"""
)

changes.append([
    str(helper.relative_to(pkg)),
    "New portable path resolver",
    "",
    digest(helper)
])

# -------------------------------------------------
# 7. Apply selected script updates
# -------------------------------------------------

for p, text in updates.items():

    before = digest(p)

    p.write_text(text)

    changes.append([
        str(p.relative_to(pkg)),
        "Portability modification only",
        before,
        digest(p)
    ])

    print("Updated:", p.name)

# -------------------------------------------------
# 8. Save permanent change manifest
# -------------------------------------------------

manifest = docs / "Portability_Changes.csv"

with manifest.open("w", newline="") as f:

    writer = csv.writer(f)

    writer.writerow([
        "File",
        "Modification",
        "Original_SHA256",
        "Modified_SHA256"
    ])

    writer.writerows(changes)

print("\n===== PORTABILITY SUMMARY =====")
print("Root-path scripts:", len(root_scripts))
print("Inventory consumers:", len(consumers))
print("Total modified MATLAB scripts:", len(updates))
print("New helper functions: 1")
print("Portable model paths:", len(rows))
print("Original records preserved:", backup)
print("Change manifest:", manifest)

print("\n===== INVENTORY CONSUMERS =====")

for name in consumers:
    print(name)

print("\n===== PORTABILITY MODIFICATIONS COMPLETED =====")

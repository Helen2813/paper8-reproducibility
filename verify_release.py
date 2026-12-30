"""Check release files and crosswalks offline with the standard library."""
import csv
import hashlib
import itertools
import subprocess
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def require(ok, context):
    if not ok:
        raise ValueError(context)


def table(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="," if name.endswith(".csv") else "\t"))


def verify_manifest(folder):
    entries = set()
    for line in (folder / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected, rel = line.split("  ", 1)
        path = folder / rel
        require(rel not in entries and not path.is_symlink() and path.is_file()
                and folder in path.resolve().parents, rel)
        require(hashlib.sha256(path.read_bytes()).hexdigest() == expected, rel)
        entries.add(rel)
    print("SHA256 PASS", folder.relative_to(ROOT), len(entries), flush=True)


def main():
    for base in (ROOT, ROOT / "data", ROOT / "code"):
        verify_manifest(base)
    rows = table("code/samples.tsv")
    ids = {s["GSM"]: s for s in rows}
    meta = table("data/data/metadata_254.tsv")
    require(254 == len(rows) == len(ids) == len(meta) and
            set(ids) == {s["GSM"] for s in meta}, "sample coverage")
    for m in meta:
        s = ids[m["GSM"]]
        for i, j in [("series", "series"), ("file_sha256", "CEL_sha256"),
                     ("mean_vector_sha256", "intensity_sha256"), ("Cook_split", "Cook_split")]:
            require(m[i] == s[j], m["GSM"] + " " + i)
    pairs = {tuple(sorted((a,b))) for a,b in itertools.combinations(ids,2)
             if ids[a]["intensity_sha256"] == ids[b]["intensity_sha256"]}
    for src, col1, col2 in [("data/data/matches_48.tsv", "A", "B"),
                            ("data/literature/01_crosswalk_48.tsv", "GSM_A", "GSM_B"),
                            ("code/pairs.tsv", "GSM_A", "GSM_B")]:
        t = table(src)
        require({tuple(sorted((r[col1],r[col2]))) for r in t} == pairs and
                len(pairs) == len(t) == 48, src)
        for r in t:
            x, y = ids[r[col1]], ids[r[col2]]
            require((r["evidence"] == "identical_file") == (x["CEL_sha256"] == y["CEL_sha256"]), src)
            if "shared_mean_sha256" in r:
                require(r["CEL_sha256_A"] == x["CEL_sha256"] and
                        r["CEL_sha256_B"] == y["CEL_sha256"] and
                        r["shared_mean_sha256"] == x["intensity_sha256"], src)
    groups = table("data/data/groups_34.tsv")
    require(len(groups) == 34 and Counter(x["test_case"] for x in groups) ==
            {"0":15,"1":19}, "34 test records")
    t = table("add/train.tsv")
    for remove, n, cases in (([],59,37), (["drop26"],33,18),
            (["drop26","possible_cross"],32,18),
            (["drop26","possible_cross","possible_internal"],30,18)):
        subset = [r for r in t if all(r[k] == "0" for k in remove)]
        require(len(subset) == n and sum(int(r["label"]) for r in subset) == cases,
                "Huang training set " + str(n))
    subprocess.run([sys.executable, "-I", "-B", "verify.py"], cwd=ROOT / "code", check=True)
    print("PASS | release checksums, 254 samples, 48 pairs and 59/33/32/30 training rosters")
    print("For the extended score checks, see add/requirements.txt and README.md.")


if __name__ == "__main__":
    main()

"""The in-house RDKit annotators' scores, in a file that needs only RDKit.

chemsampler calls `score` in its own process, with the RDKit it pins. The file
also runs on its own, with any Python that has RDKit:

    python _rdkit_scores.py <name> <input.csv> <output.csv> [<seed> ...]

The input has a `smiles` column; the output has `smiles` and `value`, empty
where RDKit cannot parse the SMILES. `tanimoto` needs the seeds. Keep this
file free of chemsampler imports.
"""

import csv
import functools
import sys

from rdkit import Chem, rdBase
from rdkit.Chem import DataStructs, Descriptors, rdFingerprintGenerator

#: Radius-2, 2048-bit Morgan fingerprints (ECFP4-like), for `tanimoto`.
_MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

#: Each annotator's name in the annotator inputs (`source: rdkit`).
NAMES = ("mw", "qed", "tanimoto")


def _read(smiles: str):
    """RDKit's molecule, or None, without RDKit's lines about what it cannot read."""
    with rdBase.BlockLogs():
        return Chem.MolFromSmiles(smiles)


@functools.lru_cache(maxsize=10_000)
def _seed_fingerprint(seed: str):
    """A seed's fingerprint, kept: a run compares with the same ones many times."""
    mol = _read(seed)
    if mol is None:
        raise ValueError(f"tanimoto needs a seed RDKit can read, got {seed!r}")
    return _MORGAN.GetFingerprint(mol)


def score(name: str, smiles_list: list[str], *seeds: str) -> list:
    """One value per SMILES, in order; None where RDKit cannot parse it."""
    if name == "tanimoto":
        return [None if n is None else n[0] for n in nearest(seeds, smiles_list)]
    scorer = {"mw": Descriptors.MolWt, "qed": Descriptors.qed}[name]
    values = []
    for smiles in smiles_list:
        mol = _read(smiles)
        values.append(None if mol is None else scorer(mol))
    return values


def nearest(seeds, smiles_list: list[str]) -> list:
    """
    For each SMILES, its highest Morgan-fingerprint Tanimoto similarity (0 to 1)
    to any of `seeds`, and that seed's position: the first of equals.
    """
    if not seeds:
        raise ValueError("tanimoto needs a seed")
    seed_fps = [_seed_fingerprint(seed) for seed in seeds]
    found = []
    for smiles in smiles_list:
        mol = _read(smiles)
        if mol is None:
            found.append(None)
            continue
        values = DataStructs.BulkTanimotoSimilarity(
            _MORGAN.GetFingerprint(mol), seed_fps
        )
        best = max(values)
        found.append((best, values.index(best)))
    return found


def read(path) -> list[float | None]:
    """The values `main` wrote, exactly (pandas' default float parser is not)."""
    with open(path, newline="") as f:
        return [
            float(row["value"]) if row["value"] else None for row in csv.DictReader(f)
        ]


def main(argv: list[str]) -> None:
    name, source, target, *seeds = argv
    with open(source, newline="") as f:
        smiles_list = [row["smiles"] for row in csv.DictReader(f)]
    values = score(name, smiles_list, *seeds)
    with open(target, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["smiles", "value"])
        for smiles, value in zip(smiles_list, values):
            writer.writerow([smiles, "" if value is None else repr(value)])


if __name__ == "__main__":
    main(sys.argv[1:])

import pandas as pd
from rdkit import Chem, rdBase


def read_smiles(smiles: str) -> Chem.Mol | None:
    """RDKit's molecule, or None, without RDKit's lines about what it cannot read."""
    with rdBase.BlockLogs():
        return Chem.MolFromSmiles(smiles)


def inchikey(smiles: str) -> str | None:
    """The molecule's standard InChIKey, or None where RDKit cannot make one."""
    mol = read_smiles(smiles)
    if mol is None:
        return None
    with rdBase.BlockLogs():
        return Chem.MolToInchiKey(mol) or None


def candidates_from_output(df: pd.DataFrame, seed_smiles: str) -> list[str]:
    """
    Read the molecules out of a one-row Hub output table with `smi_*` columns.

    Parameters
    ----------
    df : pandas.DataFrame
        Output of a Hub model run on the single compound `seed_smiles`.
    seed_smiles : str
        SMILES of the compound the model was run on.

    Returns
    -------
    list[str]
        Unique SMILES in column order, without the seed itself: RDKit-canonical,
        or as the model wrote them where RDKit cannot parse them (no annotator
        will score those, but the round's table shows them).
    """
    smi_columns = [c for c in df.columns if c.startswith("smi_")]
    raw_smiles = df.loc[0, smi_columns].dropna().tolist()

    seed_canonical = Chem.MolToSmiles(Chem.MolFromSmiles(seed_smiles))
    candidates = {}
    for smi in raw_smiles:
        smi = str(smi).strip()
        if not smi:
            continue
        mol = read_smiles(smi)
        canonical = smi if mol is None else Chem.MolToSmiles(mol)
        if canonical != seed_canonical:
            candidates[canonical] = None
    return list(candidates)

"""Design-around search: the nearest compounds outside every claim.

ILLUSTRATIVE ONLY. The claims searched against in this prototype are invented,
not real patents.

Applies a library of medicinal-chemistry transformations (reaction SMARTS) to a
parent compound, runs every product back through the membership engine, keeps
those outside ALL claims, and ranks them by Tanimoto similarity to the parent
(Morgan radius 2, 2048 bits).

NOT ASSESSED: synthetic accessibility and retained potency. A candidate
outside every claim may be unmakeable or inactive.
"""

from __future__ import annotations

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, rdFingerprintGenerator

from claims import CLAIMS
from engine import check_all

RDLogger.DisableLog("rdApp.*")

CAVEAT = ("Synthetic accessibility and retained potency are not assessed. "
          "A candidate outside every claim may be unmakeable or inactive.")

_MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

# (name, reaction SMARTS)
TRANSFORMS = [
    ("aryl F → Cl", "[c:1]F>>[c:1]Cl"),
    ("aryl Cl → F", "[c:1]Cl>>[c:1]F"),
    ("aryl Cl → Br", "[c:1]Cl>>[c:1]Br"),
    ("aryl halogen → methyl", "[c:1][F,Cl,Br]>>[c:1]C"),
    ("aryl halogen → H", "[c:1][F,Cl,Br]>>[c:1][H]"),
    ("add methyl to aryl CH", "[cH:1]>>[c:1]C"),
    ("add fluoro to aryl CH", "[cH:1]>>[c:1]F"),
    ("add nitrile to aryl CH", "[cH:1]>>[c:1]C#N"),
    ("cyclopropyl → cyclopentyl", "[*:1][CH1]1[CH2][CH2]1>>[*:1]C1CCCC1"),
    ("cyclopropyl → tert-butyl", "[*:1][CH1]1[CH2][CH2]1>>[*:1]C(C)(C)C"),
    ("isopropyl → tert-butyl", "[*:1][CH1]([CH3])[CH3]>>[*:1]C(C)(C)C"),
    ("methyl → ethyl", "[*:1][CH3]>>[*:1]CC"),
    ("methyl → CF₃", "[*:1][CH3]>>[*:1]C(F)(F)F"),
    ("phenyl → pyridinyl", "[cH;$(c1ccccc1):1]>>[n:1]"),
    ("alkyl → hydroxyalkyl", "[CH3;$([CH3][CX4]):1]>>[C:1]O"),
    ("morpholine → thiomorpholine", "[*:1]N1CCOCC1>>[*:1]N1CCSCC1"),
    ("morpholine → piperazine", "[*:1]N1CCOCC1>>[*:1]N1CCNCC1"),
    ("morpholine → azetidine", "[*:1]N1CCOCC1>>[*:1]N1CCC1"),
    ("CF₃ → cyclopropyl", "[*:1]C(F)(F)F>>[*:1]C1CC1"),
    ("CF₃ → methoxy", "[*:1]C(F)(F)F>>[*:1]OC"),
    ("CF₃ → phenyl", "[*:1]C(F)(F)F>>[*:1]c1ccccc1"),
]

_REACTIONS = [(name, AllChem.ReactionFromSmarts(sma)) for name, sma in TRANSFORMS]


def canonicalize(mol):
    """Sanitize, fold explicit Hs back in (trap 4), return canonical SMILES or None."""
    try:
        mol = Chem.Mol(mol)
        Chem.SanitizeMol(mol)
        mol = Chem.RemoveHs(mol)
        smi = Chem.MolToSmiles(mol)
        return smi if Chem.MolFromSmiles(smi) is not None else None
    except Exception:
        return None


def similarity(a: str, b: str) -> float:
    fa = _MORGAN.GetFingerprint(Chem.MolFromSmiles(a))
    fb = _MORGAN.GetFingerprint(Chem.MolFromSmiles(b))
    return DataStructs.TanimotoSimilarity(fa, fb)


def generate_analogs(smiles: str) -> list:
    """All single-transform products of ``smiles``, deduplicated by canonical SMILES.

    Symmetric sites give the same product twice and collapse here; the same
    transform at two genuinely different positions gives two different
    molecules, and both are kept.
    """
    parent = Chem.MolFromSmiles(smiles)
    parent_can = Chem.MolToSmiles(parent)
    seen = {parent_can}
    out = []
    for name, rxn in _REACTIONS:
        for products in rxn.RunReactants((parent,)):
            smi = canonicalize(products[0])
            if smi is None or smi in seen:
                continue
            seen.add(smi)
            out.append({"smiles": smi, "transform": name})
    return out


def design_around(smiles: str, claims=None, top_n: int = 8) -> list:
    """Nearest single-step analogs of ``smiles`` that fall outside every claim.

    Returns a list of dicts: smiles, transform, similarity, verdicts (one line
    per claim). Synthetic accessibility and potency are NOT assessed.
    """
    claims = claims or CLAIMS
    parent_can = Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
    clear = []
    for cand in generate_analogs(smiles):
        verdicts = check_all(cand["smiles"], claims)
        if any(v.inside for v in verdicts):
            continue
        cand["similarity"] = round(similarity(parent_can, cand["smiles"]), 3)
        cand["verdicts"] = [v.explain() for v in verdicts]
        clear.append(cand)
    clear.sort(key=lambda c: (-c["similarity"], c["smiles"]))
    return clear[:top_n]


if __name__ == "__main__":
    import sys
    smi = sys.argv[1] if len(sys.argv) > 1 else "C1CC1c1ccnc(Nc2ccc(-c3ccc(F)cc3)cc2)n1"
    print(f"Design-around from {smi}")
    print(f"NOTE: {CAVEAT}")
    for i, c in enumerate(design_around(smi), 1):
        print(f"{i:2d}. {c['similarity']:.3f}  {c['transform']:<28} {c['smiles']}")

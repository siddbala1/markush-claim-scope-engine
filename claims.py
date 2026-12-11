"""Claim store: Markush claims encoded as constraint programs.

ILLUSTRATIVE ONLY. The three claims in this module are invented for the
prototype. They are not real patents, the patent numbers are placeholders, and
nothing here describes the scope of any actual patent.

A claim is data, not code: a core scaffold (SMARTS with numbered attachment
points [*:1], [*:2], ...), a list of allowed groups per position, and a list of
provisos over the combined assignment. Membership is decided by
``engine.check_claim``; nothing here enumerates the claimed compounds.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import product
from typing import Callable, Optional

from rdkit import Chem

DISCLAIMER = (
    "The claims in this prototype are invented for illustration. "
    "They are not real patents."
)

# Sentinel SMARTS for the hydrogen option. The engine extracts a bare H
# substituent as the string "[H]" and matches it against this option directly.
HYDROGEN = "[#1]"


@dataclass
class RGroupOption:
    label: str                       # "cyclopropyl"
    smarts: str                      # "[#0][CX4H1]1[CH2][CH2]1"; [#0] = attachment
    open_ended: bool = False
    predicate: Optional[Callable] = None   # (fragment mol with dummy) -> bool
    predicate_text: str = ""

    def __post_init__(self):
        self._pattern = None
        if not self.open_ended and self.smarts != HYDROGEN:
            self._pattern = Chem.MolFromSmarts(self.smarts)
            if self._pattern is None:
                raise ValueError(f"bad SMARTS for {self.label}: {self.smarts}")

    @property
    def pattern(self):
        return self._pattern

    @property
    def display(self) -> str:
        return self.predicate_text if self.open_ended else self.label


@dataclass
class Proviso:
    text: str                                    # human-readable proviso
    check: Callable[[dict], bool]                # True = satisfied (allowed)


@dataclass
class Claim:
    claim_id: str
    patent: str
    claim_number: int
    title: str
    core_smarts: str
    core_display: str
    core_name: str
    r_groups: dict                               # "R1" -> list[RGroupOption]
    provisos: list = field(default_factory=list)  # list[Proviso]
    status: str = "Granted"                      # "Granted" | "Pending"
    jurisdiction: str = "US"
    expiry: str = ""
    note: str = ""
    verified: bool = True        # False for a record drafted by a model (extract.py)
    drafted_by: str = ""         # model name, when drafted rather than hand-encoded
    drafted_on: str = ""

    def __post_init__(self):
        self.core = Chem.MolFromSmarts(self.core_smarts)
        if self.core is None:
            raise ValueError(f"bad core SMARTS for {self.claim_id}")
        # "R1" -> index of the [*:1] atom in the core query
        self.position_atoms = {}
        for atom in self.core.GetAtoms():
            n = atom.GetAtomMapNum()
            if n:
                self.position_atoms[f"R{n}"] = atom.GetIdx()
        missing = set(self.r_groups) - set(self.position_atoms)
        if missing:
            raise ValueError(f"{self.claim_id}: no attachment point for {missing}")

    # -- descriptive helpers (display only; membership never uses these) -----

    @property
    def has_open_ended(self) -> bool:
        return any(o.open_ended for opts in self.r_groups.values() for o in opts)

    def option_counts(self) -> dict:
        return {pos: len(opts) for pos, opts in self.r_groups.items()}

    def label_combinations(self) -> int:
        """Combinations of option *labels* that survive the provisos.

        This walks the option lists (dozens of entries), not chemical space.
        An open-ended option counts once here, though it stands for an
        unbounded set of molecules.
        """
        positions = list(self.r_groups)
        total = 0
        for labels in product(*[[o.label for o in self.r_groups[p]] for p in positions]):
            assignment = dict(zip(positions, labels))
            if all(pv.check(assignment) for pv in self.provisos):
                total += 1
        return total

    def raw_combinations(self) -> int:
        n = 1
        for opts in self.r_groups.values():
            n *= len(opts)
        return n

    def combination_summary(self) -> str:
        raw, kept = self.raw_combinations(), self.label_combinations()
        s = f"{kept} label combinations"
        if kept != raw:
            s += f" ({raw} before provisos)"
        if self.has_open_ended:
            s += "; unbounded in molecules (open-ended group)"
        return s


# ---------------------------------------------------------------------------
# Shared R-group options. [#0] is the attachment point (the dummy atom the
# engine puts where the substituent met the core).
# ---------------------------------------------------------------------------

def _opt(label, smarts):
    return RGroupOption(label=label, smarts=smarts)


H = _opt("hydrogen", HYDROGEN)
METHYL = _opt("methyl", "[#0][CH3]")
ETHYL = _opt("ethyl", "[#0][CH2][CH3]")
ISOPROPYL = _opt("isopropyl", "[#0][CH1]([CH3])[CH3]")
CYCLOPROPYL = _opt("cyclopropyl", "[#0][CX4H1]1[CH2][CH2]1")
CYCLOBUTYL = _opt("cyclobutyl", "[#0][CX4H1]1[CH2][CH2][CH2]1")
MORPHOLINO = _opt("morpholin-4-yl", "[#0]N1[CH2][CH2]O[CH2][CH2]1")
PIPERIDINO = _opt("piperidin-1-yl", "[#0]N1[CH2][CH2][CH2][CH2][CH2]1")
PHENYL = _opt("phenyl", "[#0]c1[cH][cH][cH][cH][cH]1")
F_PHENYL = _opt("4-fluorophenyl", "[#0]c1[cH][cH]c(F)[cH][cH]1")
CL_PHENYL = _opt("4-chlorophenyl", "[#0]c1[cH][cH]c(Cl)[cH][cH]1")
ME_PHENYL = _opt("4-methylphenyl", "[#0]c1[cH][cH]c([CH3])[cH][cH]1")
MEO_PHENYL = _opt("4-methoxyphenyl", "[#0]c1[cH][cH]c(O[CH3])[cH][cH]1")
PYRIDIN_3_YL = _opt("pyridin-3-yl", "[#0]c1[cH]n[cH][cH][cH]1")
FLUORO = _opt("fluoro", "[#0]F")
CHLORO = _opt("chloro", "[#0]Cl")
HYDROXY = _opt("hydroxy", "[#0][OH]")
CYANO = _opt("cyano", "[#0]C#N")
AMINO = _opt("amino", "[#0][NH2]")


def _is_optionally_substituted_alkyl(mol) -> bool:
    """C1-C6 alkyl optionally substituted with 1-3 halogen or hydroxy.

    ``mol`` is the extracted fragment, with one dummy atom (atomic number 0)
    marking the attachment point and hydrogens implicit.

    Rule: acyclic sp3 carbons only, 1..6 of them, attached through carbon;
    halogen (F/Cl/Br/I) or hydroxy decorations only, at most 3 in total; any
    other heteroatom, any ring, any aromatic atom -> False.
    """
    carbons = 0
    decorations = 0
    for atom in mol.GetAtoms():
        z = atom.GetAtomicNum()
        if z == 0:
            nbrs = atom.GetNeighbors()
            if len(nbrs) != 1 or nbrs[0].GetAtomicNum() != 6:
                return False                 # must attach through a carbon
            continue
        if atom.GetIsAromatic() or atom.IsInRing():
            return False
        if z == 6:
            if atom.GetHybridization() != Chem.HybridizationType.SP3:
                return False
            carbons += 1
        elif z in (9, 17, 35, 53):
            decorations += 1
        elif z == 8:
            # hydroxy only: one heavy neighbour (a carbon) and one H
            heavy = [n for n in atom.GetNeighbors() if n.GetAtomicNum() > 1]
            if len(heavy) != 1 or heavy[0].GetAtomicNum() != 6 or atom.GetTotalNumHs() != 1:
                return False
            decorations += 1
        else:
            return False
    return 1 <= carbons <= 6 and decorations <= 3


SUBSTITUTED_ALKYL = RGroupOption(
    label="C1-C6 alkyl (opt. subst.)",
    smarts="",
    open_ended=True,
    predicate=_is_optionally_substituted_alkyl,
    predicate_text="C₁–C₆ alkyl optionally substituted with 1–3 halogen or hydroxy",
)

ARYL_LABELS = {"phenyl", "4-fluorophenyl", "4-chlorophenyl", "4-methoxyphenyl", "4-methylphenyl"}

# --- further shared options, used by claims 4-8 ----------------------------

TERT_BUTYL = _opt("tert-butyl", "[#0][CX4]([CH3])([CH3])[CH3]")
CYCLOPENTYL = _opt("cyclopentyl", "[#0][CX4H1]1[CH2][CH2][CH2][CH2]1")
CYCLOHEXYL = _opt("cyclohexyl", "[#0][CX4H1]1[CH2][CH2][CH2][CH2][CH2]1")
TRIFLUOROMETHYL = _opt("trifluoromethyl", "[#0][CX4](F)(F)F")
METHOXY = _opt("methoxy", "[#0]O[CH3]")
ETHOXY = _opt("ethoxy", "[#0]O[CH2][CH3]")
TRIFLUOROMETHOXY = _opt("trifluoromethoxy", "[#0]O[CX4](F)(F)F")
BROMO = _opt("bromo", "[#0]Br")
NITRO = _opt("nitro", "[#0][NX3](=O)=O")
ACETYL = _opt("acetyl", "[#0]C(=O)[CH3]")
CARBAMOYL = _opt("carbamoyl", "[#0]C(=O)[NH2]")
METHYLSULFONYL = _opt("methylsulfonyl", "[#0]S(=O)(=O)[CH3]")
DIMETHYLAMINO = _opt("dimethylamino", "[#0]N([CH3])[CH3]")
PYRROLIDINO = _opt("pyrrolidin-1-yl", "[#0]N1[CH2][CH2][CH2][CH2]1")
AZETIDINO = _opt("azetidin-1-yl", "[#0]N1[CH2][CH2][CH2]1")
PIPERAZINO = _opt("piperazin-1-yl", "[#0]N1[CH2][CH2][NH][CH2][CH2]1")
THIOMORPHOLINO = _opt("thiomorpholin-4-yl", "[#0]N1[CH2][CH2]S[CH2][CH2]1")
TETRAHYDROPYRANYL = _opt("tetrahydro-2H-pyran-4-yl", "[#0][CX4H1]1[CH2][CH2]O[CH2][CH2]1")
BENZYL = _opt("benzyl", "[#0][CH2]c1[cH][cH][cH][cH][cH]1")
PYRIDIN_4_YL = _opt("pyridin-4-yl", "[#0]c1[cH][cH]n[cH][cH]1")
PYRIDIN_2_YL = _opt("pyridin-2-yl", "[#0]c1n[cH][cH][cH][cH]1")
THIOPHEN_2_YL = _opt("thiophen-2-yl", "[#0]c1[cH][cH][cH]s1")
FURAN_2_YL = _opt("furan-2-yl", "[#0]c1[cH][cH][cH]o1")
ME2_PHENYL = _opt("2-methylphenyl", "[#0]c1c([CH3])[cH][cH][cH][cH]1")
CL3_PHENYL = _opt("3-chlorophenyl", "[#0]c1[cH]c(Cl)[cH][cH][cH]1")
CF3_PHENYL = _opt("4-(trifluoromethyl)phenyl", "[#0]c1[cH][cH]c([CX4](F)(F)F)[cH][cH]1")
DICL_PHENYL = _opt("3,4-dichlorophenyl", "[#0]c1[cH]c(Cl)c(Cl)[cH][cH]1")
THIAZOL_2_YL = _opt("1,3-thiazol-2-yl", "[#0]c1n[cH][cH]s1")


def _is_small_saturated_ring(mol) -> bool:
    """A saturated monocyclic 3-7 ring, with at most one ring O or N.

    The second open-ended definition in the store. Like the alkyl rule, its
    member set is unbounded in substitution patterns the list could not spell
    out, and membership in it is still decided by rule.
    """
    ring_info = mol.GetRingInfo()
    if ring_info.NumRings() != 1:
        return False
    ring = ring_info.AtomRings()[0]
    if not 3 <= len(ring) <= 7:
        return False
    heteroatoms = 0
    attached_in_ring = False
    for atom in mol.GetAtoms():
        z = atom.GetAtomicNum()
        if z == 0:
            nbrs = atom.GetNeighbors()
            attached_in_ring = len(nbrs) == 1 and nbrs[0].GetIdx() in ring
            continue
        if atom.GetIsAromatic():
            return False
        if atom.GetIdx() not in ring:
            return False                      # ring only: no pendant atoms
        if z == 6:
            if atom.GetHybridization() != Chem.HybridizationType.SP3:
                return False
        elif z in (7, 8):
            heteroatoms += 1
        else:
            return False
    return attached_in_ring and heteroatoms <= 1


SMALL_SATURATED_RING = RGroupOption(
    label="C3-C7 saturated ring",
    smarts="",
    open_ended=True,
    predicate=_is_small_saturated_ring,
    predicate_text="a saturated 3- to 7-membered monocyclic ring, optionally containing "
                   "one ring oxygen or nitrogen",
)


# ---------------------------------------------------------------------------
# The three claims
# ---------------------------------------------------------------------------

CLAIM_1 = Claim(
    claim_id="C1",
    patent="DEMO-0000001 (illustrative)",
    claim_number=1,
    title="2-Anilino-4-substituted pyrimidines",
    core_smarts="[*:1]c1ccnc(Nc2ccc([*:3])cc2)n1",
    core_name="2-anilinopyrimidine",
    core_display="Pyrimidine bearing R1 at C4 and a 4-(R3)-anilino group at C2; "
                 "all other ring positions unsubstituted.",
    r_groups={
        "R1": [CYCLOPROPYL, CYCLOBUTYL, ISOPROPYL, MORPHOLINO, PIPERIDINO, METHYL],
        "R3": [F_PHENYL, CL_PHENYL, ME_PHENYL, MEO_PHENYL, FLUORO, CHLORO, METHYL,
               MORPHOLINO, H],
    },
    provisos=[],
    status="Granted",
    jurisdiction="US",
    expiry="2032-04-18",
    note="Plain Markush, no provisos. Textbook kinase hinge-binder scaffold.",
)

CLAIM_2 = Claim(
    claim_id="C2",
    patent="DEMO-0000002 (illustrative)",
    claim_number=1,
    title="1,3-Disubstituted 4-aminopyrazolo[3,4-d]pyrimidines",
    core_smarts="[*:1]n1nc([*:2])c2c1ncnc2N",
    core_name="4-aminopyrazolo[3,4-d]pyrimidine",
    core_display="4-Aminopyrazolo[3,4-d]pyrimidine bearing R1 on N1 and R2 at C3.",
    r_groups={
        "R1": [PHENYL, F_PHENYL, CL_PHENYL, CYCLOPROPYL, METHYL, ETHYL, PIPERIDINO],
        "R2": [PHENYL, F_PHENYL, MEO_PHENYL, PYRIDIN_3_YL, H, METHYL, AMINO],
    },
    provisos=[
        Proviso(
            text="provided that when R1 is methyl, R2 is not hydrogen",
            check=lambda a: not (a.get("R1") == "methyl" and a.get("R2") == "hydrogen"),
        ),
        Proviso(
            text="provided that R1 and R2 are not both aryl (phenyl or substituted phenyl)",
            check=lambda a: not (a.get("R1") in ARYL_LABELS and a.get("R2") in ARYL_LABELS),
        ),
    ],
    status="Granted",
    jurisdiction="US",
    expiry="2034-11-02",
    note="Inter-position provisos carve holes out of the 7×7 grid.",
)

CLAIM_3 = Claim(
    claim_id="C3",
    patent="DEMO-0000003 (illustrative, application)",
    claim_number=1,
    title="6-Substituted 4-(3-R2-anilino)quinazolines",
    core_smarts="[*:1]c1ccc2ncnc(Nc3cccc([*:2])c3)c2c1",
    core_name="4-anilinoquinazoline",
    core_display="Quinazoline bearing R1 at C6 and a 3-(R2)-anilino group at C4.",
    r_groups={
        "R1": [SUBSTITUTED_ALKYL, HYDROXY, FLUORO, CHLORO, CYANO, MORPHOLINO, H],
        "R2": [CHLORO, FLUORO, METHYL, CYANO, H],
    },
    provisos=[],
    status="Pending",
    jurisdiction="US",
    expiry="2046-03-11 (if granted)",
    note="Open-ended R1: unbounded in molecules, decidable by rule.",
)

CLAIM_4 = Claim(
    claim_id="C4",
    patent="DEMO-0000004 (illustrative)",
    claim_number=1,
    title="1,3-Diaryl ureas",
    core_smarts="[*:1]c1ccc(NC(=O)Nc2cccc([*:2])c2)cc1",
    core_name="1,3-diaryl urea",
    core_display="Urea joining a 4-(R1)-phenyl group to a 3-(R2)-phenyl group.",
    r_groups={
        "R1": [CHLORO, FLUORO, BROMO, METHYL, TRIFLUOROMETHYL, METHOXY,
               TRIFLUOROMETHOXY, MORPHOLINO, H],
        "R2": [TRIFLUOROMETHYL, CHLORO, FLUORO, METHYL, METHOXY, CYANO,
               METHYLSULFONYL, H],
    },
    provisos=[
        Proviso(
            text="provided that R1 and R2 are not both hydrogen",
            check=lambda a: not (a.get("R1") == "hydrogen" and a.get("R2") == "hydrogen"),
        ),
    ],
    status="Granted",
    jurisdiction="US",
    expiry="2031-07-22",
    note="A second family with a proviso, on a scaffold unrelated to claims 1-3.",
)

CLAIM_5 = Claim(
    claim_id="C5",
    patent="DEMO-0000005 (illustrative)",
    claim_number=1,
    title="2-Anilino-1,3-thiazole-5-carboxamides",
    core_smarts="[*:1]Nc1ncc(C(=O)N[*:2])s1",
    core_name="2-amino-1,3-thiazole-5-carboxamide",
    core_display="1,3-Thiazole carrying an R1-amino group at C2 and an R2 carboxamide at C5.",
    r_groups={
        "R1": [PHENYL, ME2_PHENYL, CL3_PHENYL, F_PHENYL, PYRIDIN_2_YL, METHYL, H],
        "R2": [SMALL_SATURATED_RING, CYCLOPROPYL, METHYL, ETHYL, PHENYL, BENZYL, H],
    },
    provisos=[
        Proviso(
            text="provided that when R1 is hydrogen, R2 is not hydrogen",
            check=lambda a: not (a.get("R1") == "hydrogen" and a.get("R2") == "hydrogen"),
        ),
    ],
    status="Granted",
    jurisdiction="EP",
    expiry="2035-09-14",
    note="Second open-ended group, and the only non-US claim in the store.",
)

CLAIM_6 = Claim(
    claim_id="C6",
    patent="DEMO-0000006 (illustrative, lapsed)",
    claim_number=1,
    title="1,2-Disubstituted benzimidazoles",
    core_smarts="[*:1]n1c([*:2])nc2ccccc21",
    core_name="benzimidazole",
    core_display="Benzimidazole bearing R1 on N1 and R2 at C2; the fused benzo ring is "
                 "unsubstituted.",
    r_groups={
        "R1": [METHYL, ETHYL, BENZYL, CYCLOPROPYL, PHENYL, H],
        "R2": [CYCLOPROPYL, CYCLOPENTYL, METHYL, TRIFLUOROMETHYL, PHENYL, PYRIDIN_4_YL,
               THIOPHEN_2_YL, FURAN_2_YL, AMINO, H],
    },
    provisos=[],
    status="Expired",
    jurisdiction="US",
    expiry="2024-01-30",
    note="Expired. A compound inside an expired claim is inside it and free to practise: "
         "status is part of the answer, not a footnote.",
)

CLAIM_7 = Claim(
    claim_id="C7",
    patent="DEMO-0000007 (illustrative, application)",
    claim_number=1,
    title="1-Substituted indole-3-carboxamides",
    core_smarts="[*:1]n1cc(C(=O)N[*:2])c2ccccc21",
    core_name="indole-3-carboxamide",
    core_display="Indole bearing R1 on N1 and an R2 carboxamide at C3; the benzo ring is "
                 "unsubstituted.",
    r_groups={
        "R1": [METHYL, ETHYL, ISOPROPYL, CYCLOPROPYL, BENZYL, H],
        "R2": [TETRAHYDROPYRANYL, CYCLOHEXYL, CYCLOPENTYL, TERT_BUTYL, PHENYL,
               PYRIDIN_4_YL, METHYL, H],
    },
    provisos=[
        Proviso(
            text="provided that when R1 is hydrogen, R2 is not methyl",
            check=lambda a: not (a.get("R1") == "hydrogen" and a.get("R2") == "methyl"),
        ),
        Proviso(
            text="provided that R1 and R2 are not both aryl",
            check=lambda a: not (a.get("R1") in ARYL_LABELS and a.get("R2") in ARYL_LABELS),
        ),
    ],
    status="Pending",
    jurisdiction="US",
    expiry="2045-08-19 (if granted)",
    note="Two provisos on one claim, one of them shared in form with claim 2.",
)

CLAIM_8 = Claim(
    claim_id="C8",
    patent="DEMO-0000008 (illustrative)",
    claim_number=1,
    title="4-Substituted benzenesulfonamides",
    core_smarts="[*:1]c1ccc(S(=O)(=O)N[*:2])cc1",
    core_name="benzenesulfonamide",
    core_display="Benzenesulfonamide with R1 at the para position and R2 on the "
                 "sulfonamide nitrogen.",
    r_groups={
        "R1": [METHYL, CHLORO, FLUORO, BROMO, ACETYL, AMINO, NITRO, TRIFLUOROMETHYL,
               METHOXY, H],
        "R2": [SMALL_SATURATED_RING, METHYL, ETHYL, ISOPROPYL, PHENYL, PYRIDIN_2_YL,
               THIAZOL_2_YL, H],
    },
    provisos=[],
    status="Granted",
    jurisdiction="JP",
    expiry="2033-02-07",
    note="Large plain list on a small, very common scaffold: a wide, shallow claim.",
)

CLAIMS = [CLAIM_1, CLAIM_2, CLAIM_3, CLAIM_4, CLAIM_5, CLAIM_6, CLAIM_7, CLAIM_8]
CLAIMS_BY_ID = {c.claim_id: c for c in CLAIMS}

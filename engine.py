"""Membership engine: is compound x inside Markush claim M, and why.

ILLUSTRATIVE ONLY. The claims this engine is run against in this prototype are
invented, not real patents. Verdicts are literal-scope search results, not a
legal opinion: no doctrine of equivalents, no salt / tautomer / stereo
normalization.

Algorithm (no enumeration of the claimed set anywhere):

1. ``Chem.AddHs`` before matching, so a hydrogen can be bound by ``[*:n]``.
2. Match the core SMARTS; iterate every symmetry-distinct mapping.
3. For each mapping and position, extract the substituent actually present and
   test it against the position's allowed list.
4. Reject a mapping if any core atom carries a heavy substituent the claim does
   not account for (unspecified Markush positions are hydrogen).
5. Evaluate the provisos over the label assignment.
6. First mapping that satisfies everything -> INSIDE, with that assignment as
   the explanation; otherwise report the most informative failure.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

from rdkit import Chem

from claims import CLAIMS, HYDROGEN, Claim

# Failure ranks: higher = more informative to the reader.
RANK_PROVISO = 3          # substituents fit the lists, a proviso excludes the combination
RANK_REJECTED = 2         # a real substituent is not among the allowed groups
RANK_UNCLAIMED = 1        # core carries a substituent at a position the claim leaves as H
RANK_HYDROGEN = 0         # position read as hydrogen where H is not allowed
RANK_NO_CORE = -1


@dataclass
class Verdict:
    claim_id: str
    inside: bool
    core_matched: bool
    assignment: dict = field(default_factory=dict)   # "R1" -> option label
    fragments: dict = field(default_factory=dict)    # "R1" -> fragment SMILES
    open_ended: list = field(default_factory=list)   # positions matched by a rule
    reason: str = ""
    failure_rank: int = RANK_NO_CORE
    status: str = ""
    jurisdiction: str = ""
    expiry: str = ""
    smiles: str = ""

    def explain(self) -> str:
        legal = f"{self.status}, {self.jurisdiction}, exp. {self.expiry}"
        if self.inside:
            parts = ", ".join(
                f"{p} = {self.fragments[p].lstrip('*')} (open-ended: {lab})"
                if p in self.open_ended else f"{p} = {lab}"
                for p, lab in self.assignment.items())
            return f"INSIDE {self.claim_id} ({legal}): {parts}"
        return f"OUTSIDE {self.claim_id} ({legal}): {self.reason}"

    def to_dict(self) -> dict:
        return {
            "claim_id": self.claim_id,
            "inside": self.inside,
            "core_matched": self.core_matched,
            "assignment": self.assignment,
            "fragments": self.fragments,
            "open_ended": self.open_ended,
            "reason": self.reason,
            "failure_rank": None if self.inside else self.failure_rank,
            "explain": self.explain(),
            "status": self.status,
            "jurisdiction": self.jurisdiction,
            "expiry": self.expiry,
        }


# ---------------------------------------------------------------------------
# Step helpers (public so the notebook can show each stage)
# ---------------------------------------------------------------------------

def prepare(smiles: str):
    """Parse and add explicit hydrogens (hydrogen is a real R-group value)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"could not parse SMILES: {smiles}")
    return Chem.AddHs(mol)


def core_matches(mol, claim: Claim):
    """Every symmetry-distinct mapping of the claim core onto ``mol``."""
    return mol.GetSubstructMatches(claim.core, uniquify=True, maxMatches=10000)


def extract_substituent(mol, match, subst_idx):
    """Cut out the substituent whose first atom is ``subst_idx``.

    Returns ``(fragment_mol, is_hydrogen)``; ``fragment_mol`` carries a dummy
    atom (atomic number 0) at the attachment point and implicit hydrogens.
    Returns ``(None, False)`` if the group is not a single-point R-group
    (fused, spiro, or bonded to the core at two places).

    Trap 1: the matched [*:n] atom is the first atom OF the substituent, not
    the scaffold position it hangs from.
    """
    atom = mol.GetAtomWithIdx(subst_idx)
    if atom.GetAtomicNum() == 1:
        return None, True

    match_set = set(match)
    core = match_set - {subst_idx}
    anchors = [nb.GetIdx() for nb in atom.GetNeighbors() if nb.GetIdx() in core]
    if len(anchors) != 1:
        return None, False                      # fused or spiro to the core
    anchor = anchors[0]

    # Walk the substituent, never entering the core.
    keep = {subst_idx}
    stack = [subst_idx]
    while stack:
        cur = stack.pop()
        for nb in mol.GetAtomWithIdx(cur).GetNeighbors():
            j = nb.GetIdx()
            if j in keep:
                continue
            if j in match_set:
                if cur == subst_idx and j == anchor:
                    continue
                return None, False              # second attachment to the core
            keep.add(j)
            stack.append(j)

    # Trap 2: build by deletion so ring/aromaticity perception survives.
    bond_type = mol.GetBondBetweenAtoms(anchor, subst_idx).GetBondType()
    rw = Chem.RWMol(mol)
    dummy = rw.AddAtom(Chem.Atom(0))
    # Trap 3: the dummy bonds to exactly one seed atom.
    rw.AddBond(dummy, subst_idx, bond_type)
    for idx in sorted(set(range(mol.GetNumAtoms())) - keep, reverse=True):
        rw.RemoveAtom(idx)
    frag = rw.GetMol()
    try:
        Chem.SanitizeMol(frag)
    except Exception:
        return None, False
    # Trap 4: fold the explicit Hs from AddHs back in before counting.
    frag = Chem.RemoveHs(frag)
    return frag, False


def fragment_smiles(frag, is_hydrogen: bool) -> str:
    if is_hydrogen:
        return "[H]"
    if frag is None:
        return "?"
    dummy = next(a.GetIdx() for a in frag.GetAtoms() if a.GetAtomicNum() == 0)
    return Chem.MolToSmiles(frag, rootedAtAtom=dummy)   # "*C1CC1": attachment first


def _heavy_count(mol) -> int:
    return sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)


def match_option(frag, is_hydrogen: bool, options):
    """Return the first option the fragment *is* (not merely contains)."""
    for opt in options:
        if is_hydrogen:
            if not opt.open_ended and opt.smarts == HYDROGEN:
                return opt
            continue
        if frag is None or (not opt.open_ended and opt.smarts == HYDROGEN):
            continue
        if opt.open_ended:
            if opt.predicate(frag):
                return opt
            continue
        # Same heavy-atom count (dummy excluded), then substructure match.
        if _heavy_count(frag) == _heavy_count(opt.pattern) and frag.HasSubstructMatch(opt.pattern):
            return opt
    return None


def unclaimed_substituents(mol, match, claim: Claim):
    """Heavy atoms hanging off core atoms that the claim does not account for."""
    position_idxs = {match[i] for i in claim.position_atoms.values()}
    core_idxs = set(match) - position_idxs
    found = []
    for i in core_idxs:
        for nb in mol.GetAtomWithIdx(i).GetNeighbors():
            j = nb.GetIdx()
            if nb.GetAtomicNum() > 1 and j not in match:
                found.append((i, j))
    return found


def _allowed_text(options) -> str:
    return ", ".join(o.display for o in options)


# ---------------------------------------------------------------------------
# The membership check
# ---------------------------------------------------------------------------

def evaluate_mapping(mol, match, claim: Claim):
    """Evaluate one core mapping. Returns (inside, rank, reason, assignment, fragments)."""
    assignment, fragments = {}, {}
    rejected_real, rejected_h = [], []
    for pos, q_idx in claim.position_atoms.items():
        subst_idx = match[q_idx]
        frag, is_h = extract_substituent(mol, match, subst_idx)
        fragments[pos] = fragment_smiles(frag, is_h)
        options = claim.r_groups[pos]
        opt = match_option(frag, is_h, options)
        if opt is not None:
            assignment[pos] = opt.label
        elif is_h:
            rejected_h.append(pos)
        else:
            rejected_real.append(pos)

    if rejected_real:
        pos = rejected_real[0]
        frag = fragments[pos]
        if frag == "?":
            why = f"{pos} is not a single-point substituent (fused or bridged to the core)"
        else:
            why = (f"{pos} is {frag[1:] if frag.startswith('*') else frag}, which is not "
                   f"among the allowed groups ({_allowed_text(claim.r_groups[pos])})")
        return False, RANK_REJECTED, why, assignment, fragments

    extra = unclaimed_substituents(mol, match, claim)
    if extra:
        _, j = extra[0]
        sym = mol.GetAtomWithIdx(j).GetSymbol()
        why = (f"the core carries an extra substituent (starting with {sym}) at a "
               f"position the claim leaves unsubstituted")
        return False, RANK_UNCLAIMED, why, assignment, fragments

    if rejected_h:
        pos = rejected_h[0]
        why = (f"{pos} is hydrogen, which is not among the allowed groups "
               f"({_allowed_text(claim.r_groups[pos])})")
        return False, RANK_HYDROGEN, why, assignment, fragments

    for pv in claim.provisos:
        if not pv.check(assignment):
            parts = ", ".join(f"{p} = {lab}" for p, lab in assignment.items())
            why = (f"substituents fit the lists ({parts}), but the claim excludes "
                   f"this combination: {pv.text}")
            return False, RANK_PROVISO, why, assignment, fragments

    return True, None, "", assignment, fragments


def _canonical(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(mol) if mol is not None else smiles


class UnverifiedClaimError(RuntimeError):
    """Raised when a model-drafted, unverified claim is used to decide membership."""


def check_claim(smiles: str, claim: Claim, allow_unverified: bool = False) -> Verdict:
    """Is ``smiles`` inside ``claim``? Returns a Verdict with the explanation.

    A claim drafted by a model (``verified=False``; see extract.py) is refused
    unless ``allow_unverified=True``, so a draft cannot quietly become a verdict.
    """
    if not getattr(claim, "verified", True) and not allow_unverified:
        raise UnverifiedClaimError(
            f"{claim.claim_id} was drafted by {claim.drafted_by or 'a model'} on "
            f"{claim.drafted_on or 'an unknown date'} and has not been verified by a "
            f"human. Verify it against the claim text, set verified=True, or pass "
            f"allow_unverified=True to evaluate it anyway."
        )
    mol = prepare(smiles)
    base = dict(claim_id=claim.claim_id, status=claim.status,
                jurisdiction=claim.jurisdiction, expiry=claim.expiry,
                smiles=_canonical(smiles))

    matches = core_matches(mol, claim)
    if not matches:
        return Verdict(inside=False, core_matched=False,
                       reason=f"core absent (no {claim.core_name} scaffold)",
                       failure_rank=RANK_NO_CORE, **base)

    best = None
    for match in matches:
        inside, rank, reason, assignment, fragments = evaluate_mapping(mol, match, claim)
        if inside:
            open_pos = [p for p, lab in assignment.items()
                        if any(o.open_ended and o.label == lab for o in claim.r_groups[p])]
            return Verdict(inside=True, core_matched=True, assignment=assignment,
                           fragments=fragments, open_ended=open_pos, failure_rank=0, **base)
        if best is None or rank > best[0]:
            best = (rank, reason, assignment, fragments)

    rank, reason, assignment, fragments = best
    return Verdict(inside=False, core_matched=True, assignment=assignment,
                   fragments=fragments, reason=reason, failure_rank=rank, **base)


def check_all(smiles: str, claims=None, allow_unverified: bool = False) -> list:
    """Verdicts for ``smiles`` against every claim in ``claims`` (default: all)."""
    return [check_claim(smiles, c, allow_unverified) for c in (claims or CLAIMS)]


def inside_any(smiles: str, claims=None) -> bool:
    return any(v.inside for v in check_all(smiles, claims))


USAGE = """usage: python engine.py "<SMILES>" ["<SMILES>" ...]

Reports, for each compound, whether it falls inside each claim in the store,
and why. Claims are invented for this prototype; verdicts are not legal advice.

example:
  python engine.py "CC(C)c1ccnc(Nc2ccc(F)cc2)n1\""""


def main(argv) -> int:
    if not argv:
        print(USAGE)
        return 2
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")        # we report parse failures ourselves
    status = 0
    for smi in argv:
        print(smi)
        try:
            verdicts = check_all(smi)
        except ValueError as exc:
            print(f"  could not read that SMILES: {exc}")
            status = 1
            continue
        for v in verdicts:
            print("  " + v.explain())
    return status


if __name__ == "__main__":
    import sys
    sys.exit(main(sys.argv[1:]))

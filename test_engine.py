"""Test suite for the Markush claim-scope engine.

ILLUSTRATIVE ONLY. The claims under test are invented, not real patents.

Groups: the 13 core membership cases, membership over the claims added later,
the lookup feature, the blind-spot proof, and design-around. Run with
``python test_engine.py``; the exit code is the number of failures.
"""

import copy
import sys

from claims import CLAIMS_BY_ID
from design_around import design_around, similarity
from engine import UnverifiedClaimError, check_claim
from search import NOT_IN_STORE, lookup, lookup_claim, lookup_molecule

C1, C2, C3 = CLAIMS_BY_ID["C1"], CLAIMS_BY_ID["C2"], CLAIMS_BY_ID["C3"]
C4, C5 = CLAIMS_BY_ID["C4"], CLAIMS_BY_ID["C5"]
C6, C7, C8 = CLAIMS_BY_ID["C6"], CLAIMS_BY_ID["C7"], CLAIMS_BY_ID["C8"]

failures = 0


def report(ok: bool, name: str, detail: str = ""):
    global failures
    if not ok:
        failures += 1
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"\n         {detail}" if detail else ""))


# ---------------------------------------------------------------------------
# 1. Membership: 13 cases
# ---------------------------------------------------------------------------
# (claim, case, smiles, expected_inside, check on the verdict)
MEMBERSHIP = [
    (C1, "cyclopropyl + 4-fluorophenyl", "C1CC1c1ccnc(Nc2ccc(-c3ccc(F)cc3)cc2)n1", True,
     lambda v: v.assignment == {"R1": "cyclopropyl", "R3": "4-fluorophenyl"}),
    (C1, "isopropyl + fluoro", "CC(C)c1ccnc(Nc2ccc(F)cc2)n1", True,
     lambda v: v.assignment == {"R1": "isopropyl", "R3": "fluoro"}),
    (C1, "morpholino + 4-methoxyphenyl", "C1COCCN1c1ccnc(Nc2ccc(-c3ccc(OC)cc3)cc2)n1", True,
     lambda v: v.assignment == {"R1": "morpholin-4-yl", "R3": "4-methoxyphenyl"}),
    (C1, "tert-butyl at R1", "CC(C)(C)c1ccnc(Nc2ccc(F)cc2)n1", False,
     lambda v: v.core_matched and v.reason.startswith("R1 is C(C)(C)C")
     and "not among the allowed groups" in v.reason),
    (C1, "aspirin", "CC(=O)Oc1ccccc1C(=O)O", False,
     lambda v: not v.core_matched and "core absent" in v.reason),
    (C2, "phenyl + hydrogen", "Nc1ncnc2c1cnn2-c1ccccc1", True,
     lambda v: v.assignment == {"R1": "phenyl", "R2": "hydrogen"}),
    (C2, "cyclopropyl + pyridin-3-yl", "Nc1ncnc2c1c(-c1cccnc1)nn2C1CC1", True,
     lambda v: v.assignment == {"R1": "cyclopropyl", "R2": "pyridin-3-yl"}),
    (C2, "R1 methyl, R2 hydrogen (proviso A)", "Cn1ncc2c1ncnc2N", False,
     lambda v: "when R1 is methyl, R2 is not hydrogen" in v.reason
     and v.assignment == {"R1": "methyl", "R2": "hydrogen"}),
    (C2, "R1 and R2 both aryl (proviso B)", "Nc1ncnc2c1c(-c1ccc(OC)cc1)nn2-c1ccc(F)cc1", False,
     lambda v: "not both aryl" in v.reason),
    (C3, "R1 = CF3 (open-ended)", "FC(F)(F)c1ccc2ncnc(Nc3cccc(Cl)c3)c2c1", True,
     lambda v: "R1" in v.open_ended and v.assignment["R2"] == "chloro"),
    (C3, "R1 = 2-hydroxyethyl (open-ended)", "OCCc1ccc2ncnc(Nc3cccc(F)c3)c2c1", True,
     lambda v: "R1" in v.open_ended and v.fragments["R1"] == "*CCO"),
    (C3, "R1 = phenyl (not alkyl)", "c1ccc(cc1)-c1ccc2ncnc(Nc3cccc(Cl)c3)c2c1", False,
     lambda v: v.reason.startswith("R1 is c1ccccc1")),
    (C3, "R1 = heptyl (exceeds C6)", "CCCCCCCc1ccc2ncnc(Nc3cccc(Cl)c3)c2c1", False,
     lambda v: v.reason.startswith("R1 is CCCCCCC")),
]

# Claims added after the original three. Same engine, no new machinery.
MEMBERSHIP_EXTENDED = [
    (C4, "chloro + trifluoromethyl", "Clc1ccc(NC(=O)Nc2cccc(C(F)(F)F)c2)cc1", True,
     lambda v: v.assignment == {"R1": "chloro", "R2": "trifluoromethyl"}),
    (C4, "both hydrogen (proviso)", "c1ccc(NC(=O)Nc2ccccc2)cc1", False,
     lambda v: "not both hydrogen" in v.reason),
    (C4, "ethoxy at R1, not listed", "CCOc1ccc(NC(=O)Nc2cccc(Cl)c2)cc1", False,
     lambda v: v.reason.startswith("R1 is OCC")),
    (C5, "2-methylphenyl + cyclopropyl", "Cc1ccccc1Nc1ncc(C(=O)NC2CC2)s1", True,
     lambda v: v.assignment["R1"] == "2-methylphenyl"),
    (C5, "oxane at R2 (open-ended ring)", "Cc1ccccc1Nc1ncc(C(=O)NC2CCOCC2)s1", True,
     lambda v: "R2" in v.open_ended),
    (C5, "9-membered ring exceeds C3-C7", "Cc1ccccc1Nc1ncc(C(=O)NC2CCCCCCCC2)s1", False,
     lambda v: v.reason.startswith("R2 is C1CCCCCCCC1")),
    (C6, "methyl + cyclopropyl, expired claim", "Cn1c(C2CC2)nc2ccccc21", True,
     lambda v: v.inside and v.status == "Expired"),
    (C6, "extra methyl on the benzo ring", "Cn1c(C2CC2)nc2cc(C)ccc21", False,
     lambda v: "extra substituent" in v.reason),
    (C7, "methyl + oxan-4-yl", "Cn1cc(C(=O)NC2CCOCC2)c2ccccc21", True,
     lambda v: v.assignment == {"R1": "methyl", "R2": "tetrahydro-2H-pyran-4-yl"}),
    (C7, "R1 hydrogen, R2 methyl (proviso)", "[H]n1cc(C(=O)NC)c2ccccc21", False,
     lambda v: "R2 is not methyl" in v.reason),
    (C8, "methyl + cyclopropyl", "Cc1ccc(S(=O)(=O)NC2CC2)cc1", True,
     lambda v: "R2" in v.open_ended),
    (C8, "N-methylpiperidine is not a bare ring", "Cc1ccc(S(=O)(=O)NC2CCN(C)CC2)cc1", False,
     lambda v: v.reason.startswith("R2 is")),
]

print("Membership")
for claim, name, smi, expected, check in MEMBERSHIP:
    v = check_claim(smi, claim)
    ok = v.inside == expected and check(v)
    report(ok, f"Claim {claim.claim_id[1]}: {name}", v.explain())

print("\nMembership over the claims added later")
for claim, name, smi, expected, check in MEMBERSHIP_EXTENDED:
    v = check_claim(smi, claim)
    ok = v.inside == expected and check(v)
    report(ok, f"Claim {claim.claim_id[1:]}: {name}", v.explain())

# ---------------------------------------------------------------------------
# 1b. Unverified claims must not decide anything
# ---------------------------------------------------------------------------
print("\nUnverified-claim guard")
_draft = copy.copy(C1)
_draft.verified, _draft.drafted_by, _draft.drafted_on = False, "a-model", "2026-01-01"
try:
    check_claim("CC(C)c1ccnc(Nc2ccc(F)cc2)n1", _draft)
    report(False, "an unverified claim is refused", "no exception raised")
except UnverifiedClaimError:
    report(True, "an unverified claim is refused")
_forced = check_claim("CC(C)c1ccnc(Nc2ccc(F)cc2)n1", _draft, allow_unverified=True)
report(_forced.inside, "allow_unverified=True evaluates it anyway", _forced.explain())

# ---------------------------------------------------------------------------
# 1c. Lookup: the user-input path
# ---------------------------------------------------------------------------
print("\nLookup")
_m = lookup_molecule("CC(C)c1ccnc(Nc2ccc(F)cc2)n1")
report(_m["ok"] and _m["inside"] == ["C1"] and _m["in_store"],
       "a covered molecule reports the claims it is inside", _m["message"])

_m = lookup_molecule("CC(C)(C)c1ccnc(Nc2ccc(F)cc2)n1")
report(_m["ok"] and not _m["inside"] and _m["scaffold_known"],
       "a known scaffold outside every claim is not reported as unknown", _m["message"])

_m = lookup_molecule("CC(=O)Oc1ccccc1C(=O)O")
report(_m["ok"] and not _m["in_store"] and NOT_IN_STORE in _m["message"],
       "an unknown scaffold says the claim is not in the store yet", _m["message"])

_m = lookup_molecule("not a molecule at all")
report(not _m["ok"], "an unreadable structure is reported as unreadable", str(_m.get("error")))

_c = lookup_claim("A compound of formula I, a quinazoline bearing R1 at the 6-position")
report(_c["ok"] and _c["in_store"] and any(h["claim_id"] == "C3" for h in _c["matches"]),
       "claim text over a stored family finds that family", _c["message"][:80])

_c = lookup_claim("A compound of formula I, an indolizine bearing R1 at the 3-position")
report(_c["ok"] and not _c["in_store"] and NOT_IN_STORE in _c["message"],
       "claim text over an unknown family says it is not in the store yet")

report(lookup("CC(C)c1ccnc(Nc2ccc(F)cc2)n1")["kind"] == "molecule",
       "a bare SMILES string routes to the molecule path")
report(lookup("A compound of formula I, wherein R1 is methyl and R2 is chloro")["kind"] == "claim",
       "prose routes to the claim path")

# ---------------------------------------------------------------------------
# 2. Blind-spot proof
# ---------------------------------------------------------------------------
EXEMPLIFIED = [
    "C1CC1c1ccnc(Nc2ccc(-c3ccc(F)cc3)cc2)n1",
    "CC(C)c1ccnc(Nc2ccc(F)cc2)n1",
    "Cc1ccnc(Nc2ccc(Cl)cc2)n1",
    "C1CCC1c1ccnc(Nc2ccc(C)cc2)n1",
]
BLIND_SPOT_QUERY = "O1CCN(CC1)c1ccnc(Nc2ccc(N3CCOCC3)cc2)n1"
CUTOFF = 0.70

print("\nBlind-spot proof")
sims = [similarity(BLIND_SPOT_QUERY, e) for e in EXEMPLIFIED]
best = max(sims)
for e, s in zip(EXEMPLIFIED, sims):
    print(f"         {s:.3f}  {e}")
report(best < CUTOFF, f"best Tanimoto to exemplified compounds is {best:.3f} (< {CUTOFF})")
v = check_claim(BLIND_SPOT_QUERY, C1)
report(v.inside and v.assignment == {"R1": "morpholin-4-yl", "R3": "morpholin-4-yl"},
       "engine returns INSIDE claim 1 with R1 = R3 = morpholin-4-yl", v.explain())
report(abs(best - 0.370) < 0.005, f"similarity matches reference 0.370 (got {best:.3f})")

# ---------------------------------------------------------------------------
# 3. Design-around
# ---------------------------------------------------------------------------
print("\nDesign-around")
LEAD = EXEMPLIFIED[0]
cands = design_around(LEAD)
for c in cands[:3]:
    print(f"         {c['similarity']:.3f}  {c['transform']:<28} {c['smiles']}")
report(len(cands) >= 3, f"{len(cands)} candidates clear of every claim (>= 3)")
report(bool(cands) and cands[0]["transform"].startswith("cyclopropyl") and "cyclopentyl" in cands[0]["transform"]
       and abs(cands[0]["similarity"] - 0.895) < 0.005,
       "best candidate is cyclopropyl → cyclopentyl at ~0.895")

print(f"\n{failures} failure(s)")
sys.exit(failures)

"""Test suite for the Markush claim-scope engine.

ILLUSTRATIVE ONLY. The claims under test are invented, not real patents.

Three groups: 13 membership cases, the blind-spot proof, and design-around.
Run with ``python test_engine.py``; the exit code is the number of failures.
"""

import sys

from claims import CLAIMS_BY_ID
from design_around import design_around, similarity
from engine import check_claim

C1, C2, C3 = CLAIMS_BY_ID["C1"], CLAIMS_BY_ID["C2"], CLAIMS_BY_ID["C3"]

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

print("Membership")
for claim, name, smi, expected, check in MEMBERSHIP:
    v = check_claim(smi, claim)
    ok = v.inside == expected and check(v)
    report(ok, f"Claim {claim.claim_id[1]}: {name}", v.explain())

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

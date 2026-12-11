"""Test suite for the Markush claim-scope engine.

ILLUSTRATIVE ONLY. The claims under test are invented, not real patents.

Groups: the 13 core membership cases, membership over the claims added later,
the lookup feature, the blind-spot proof, and design-around. Run with
``python test_engine.py``; the exit code is the number of failures.
"""

import copy
import os
import sys
import tempfile
from pathlib import Path

from claims import CLAIMS_BY_ID
from design_around import design_around, similarity
from engine import UnverifiedClaimError, check_claim
from extract import (DraftedClaim, compare_to_handcoded, draft_claim, key_source,
                     read_env_file, resolve_key)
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
# 1d. Claim-drafting machinery, exercised offline
# ---------------------------------------------------------------------------
# These run without an API key. They test the checking that surrounds drafting --
# validation and divergence reporting -- NOT the drafting itself. The fixtures
# below are hand-written to stand in for a model reply; they are not output any
# model produced. Whether Claude drafts a faithful record is a separate question
# that only `extract.py --roundtrip` with a real key can answer.
print("\nClaim-drafting machinery (offline; drafting itself is not exercised)")

FAITHFUL_C1 = {
    "title": "2-Anilino-4-substituted pyrimidines",
    "core_name": "2-anilinopyrimidine",
    "core_display": "Pyrimidine bearing R1 at C4 and a 4-(R3)-anilino group at C2.",
    "core_smarts": "[*:1]c1ccnc(Nc2ccc([*:3])cc2)n1",
    "r_groups": {
        "R1": [{"label": l, "smarts": sm} for l, sm in [
            ("cyclopropyl", "[#0][CX4H1]1[CH2][CH2]1"),
            ("cyclobutyl", "[#0][CX4H1]1[CH2][CH2][CH2]1"),
            ("isopropyl", "[#0][CH1]([CH3])[CH3]"),
            ("morpholin-4-yl", "[#0]N1[CH2][CH2]O[CH2][CH2]1"),
            ("piperidin-1-yl", "[#0]N1[CH2][CH2][CH2][CH2][CH2]1"),
            ("methyl", "[#0][CH3]")]],
        "R3": [{"label": l, "smarts": sm} for l, sm in [
            ("4-fluorophenyl", "[#0]c1[cH][cH]c(F)[cH][cH]1"),
            ("4-chlorophenyl", "[#0]c1[cH][cH]c(Cl)[cH][cH]1"),
            ("4-methylphenyl", "[#0]c1[cH][cH]c([CH3])[cH][cH]1"),
            ("4-methoxyphenyl", "[#0]c1[cH][cH]c(O[CH3])[cH][cH]1"),
            ("fluoro", "[#0]F"), ("chloro", "[#0]Cl"), ("methyl", "[#0][CH3]"),
            ("morpholin-4-yl", "[#0]N1[CH2][CH2]O[CH2][CH2]1"),
            ("hydrogen", "[#1]")]],
    },
    "provisos": [],
}

_faithful = DraftedClaim(
    title=FAITHFUL_C1["title"], core_name=FAITHFUL_C1["core_name"],
    core_display=FAITHFUL_C1["core_display"], core_smarts=FAITHFUL_C1["core_smarts"],
    r_groups=FAITHFUL_C1["r_groups"], provisos=FAITHFUL_C1["provisos"])

report(_faithful.verified is False, "a drafted record is unverified by construction")
report(_faithful.validation_errors() == [], "a well-formed record passes validation",
       str(_faithful.validation_errors()))
report(compare_to_handcoded("C1", _faithful) == [],
       "a faithful record shows no divergence from the hand-encoded claim")

_lossy = copy.deepcopy(_faithful)
_lossy.r_groups["R1"] = _lossy.r_groups["R1"][:4]          # drops two options
_lossy.r_groups["R3"].append({"label": "ethyl", "smarts": "[#0][CH2][CH3]"})
_findings = compare_to_handcoded("C1", _lossy)
report(any("R1" in f and "absent from draft" in f for f in _findings),
       "a dropped option is reported as divergence",
       next((f for f in _findings if "absent" in f), ""))
report(any("R3" in f and "adds options" in f for f in _findings),
       "an invented option is reported as divergence",
       next((f for f in _findings if "adds options" in f), ""))

_malformed = DraftedClaim(
    title="t", core_name="c", core_display="d",
    core_smarts="[*:1]c1ccnc(Nc2ccc([*:3])cc2)n1",
    r_groups={"R1": [{"label": "broken", "smarts": "[#0]((("}],
              "R9": [{"label": "vague", "open_ended": True}]})
_errs = _malformed.validation_errors()
report(any("does not parse" in e for e in _errs), "unparseable option SMARTS is caught")
report(any("no [*:9]" in e for e in _errs), "a position with no attachment point is caught")
report(any("no predicate_text" in e for e in _errs),
       "an open-ended option with no wording is caught")
report(_malformed.needs_predicates() == ["R9/vague"],
       "open-ended options are listed as needing a hand-written predicate")

try:
    draft_claim("A compound of formula I", api_key="")
    report(False, "drafting without a key is refused", "no exception raised")
except RuntimeError as exc:
    report("ANTHROPIC_API_KEY" in str(exc), "drafting without a key is refused", str(exc).split(chr(10))[0])

# ---------------------------------------------------------------------------
# 1d. Finding the API key
# ---------------------------------------------------------------------------
# No key is involved in any of this. These check where a key would be looked
# for, and -- more to the point -- that an explicitly empty key is never
# quietly replaced by one found elsewhere, which would turn a test into a
# billed API call.
print("\nAPI key resolution (no key used)")

with tempfile.TemporaryDirectory() as _tmp:
    _envf = Path(_tmp) / ".env"
    _envf.write_text('# a comment\n'
                     'export ANTHROPIC_API_KEY="sk-ant-from-file"\n'
                     'OTHER = plain\n'
                     'junk line with no equals sign\n')
    _parsed = read_env_file(_envf)
    report(_parsed.get("ANTHROPIC_API_KEY") == "sk-ant-from-file",
           "a .env file is parsed past comments, export and quotes")
    report(_parsed.get("OTHER") == "plain", "whitespace around = is tolerated")
    report("junk line with no equals sign" not in str(_parsed),
           "a malformed .env line is skipped rather than raising")
    report(read_env_file(Path(_tmp) / "absent") == {},
           "a missing .env file reads as empty, not an error")
    report("OTHER" not in os.environ,
           "reading a .env file does not mutate the process environment")

report(resolve_key("sk-explicit") == "sk-explicit", "an explicit key is used as given")
report(resolve_key("") is None,
       "an explicit empty key resolves to no key, never a fallback",
       "this is what stops a no-key test from spending money")

_saved = os.environ.pop("ANTHROPIC_API_KEY", None)
try:
    report(resolve_key() is None or key_source() == ".env file",
           "with no environment variable, only a .env file can supply a key")
    os.environ["ANTHROPIC_API_KEY"] = "sk-from-env"
    report(resolve_key() == "sk-from-env", "the environment variable is used when set")
    report(key_source() == "ANTHROPIC_API_KEY in the environment",
           "the environment takes precedence over a .env file")
    report("sk-from-env" not in key_source(), "the key itself is never reported, only its source")
finally:
    os.environ.pop("ANTHROPIC_API_KEY", None)
    if _saved is not None:
        os.environ["ANTHROPIC_API_KEY"] = _saved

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

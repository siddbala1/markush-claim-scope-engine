"""Look up your own molecule or claim against the claim store.

ILLUSTRATIVE ONLY. The claim store holds three invented claims, not real
patents. Nothing here is a clearance or a legal opinion.

Two kinds of query:

  molecule   a SMILES string, checked for membership in every stored claim
  claim      claim text, checked against what the store already holds

The important case is the negative one. If no stored claim covers a molecule,
that is not clearance — it usually means the store has no claim for that
chemical family at all. This module distinguishes the two and says which.

Usage:
    python search.py                              # interactive
    python search.py "CC(C)c1ccnc(Nc2ccc(F)cc2)n1"
    python search.py --claim "A compound of formula I, wherein ..."
"""

from __future__ import annotations

import argparse
import re
import sys

from rdkit import Chem, RDLogger

from claims import CLAIMS, DISCLAIMER
from design_around import design_around
from engine import check_all, core_matches, prepare

RDLogger.DisableLog("rdApp.*")

NOT_IN_STORE = "This claim isn't in the engine's database yet."

# Words that identify a stored claim's chemical family in free text.
CLAIM_KEYWORDS = {
    "C1": ["anilinopyrimidine", "2-anilino", "pyrimidin", "pyrimidine"],
    "C2": ["pyrazolo[3,4-d]pyrimidin", "pyrazolopyrimidin", "4-aminopyrazolo", "pyrazolo"],
    "C3": ["anilinoquinazolin", "quinazolin", "quinazoline"],
}


def looks_like_smiles(text: str) -> bool:
    """A cheap guess at whether the input is a structure or prose.

    Anything without whitespace is taken as an attempted structure, even when
    it does not parse, so a typo in a SMILES string is reported as a typo
    rather than silently treated as claim text.
    """
    text = text.strip()
    if not text:
        return False
    if not re.search(r"\s", text):
        return True
    return len(text.split()) <= 3 and Chem.MolFromSmiles(text) is not None


# ---------------------------------------------------------------------------
# Molecule lookup
# ---------------------------------------------------------------------------

def lookup_molecule(smiles: str, want_design_around: bool = True) -> dict:
    """Check a molecule against every stored claim.

    Returns a dict with: ok, error, smiles, verdicts, inside (list of claim
    ids), scaffold_known (did any claim's core match at all), message,
    design_around.
    """
    text = smiles.strip()
    mol = Chem.MolFromSmiles(text)
    if mol is None:
        return {"ok": False, "error": f"That is not a SMILES string I can read: {text!r}",
                "smiles": text}

    verdicts = check_all(text)
    inside = [v.claim_id for v in verdicts if v.inside]
    scaffold_known = any(v.core_matched for v in verdicts)

    if inside:
        message = (f"Inside {len(inside)} of {len(verdicts)} stored claims: "
                   f"{', '.join(inside)}.")
    elif scaffold_known:
        message = ("Outside every stored claim, but the engine recognised the scaffold — "
                   "a stored claim covers this chemical family and this compound falls "
                   "outside it for the reason given below.")
    else:
        message = (f"{NOT_IN_STORE} No stored claim uses this scaffold, so the engine has "
                   f"nothing to compare against. This is not clearance: it means the "
                   f"store of {len(CLAIMS)} invented claims has no claim for this "
                   f"chemical family.")

    result = {
        "ok": True, "error": None,
        "smiles": Chem.MolToSmiles(mol),
        "input": text,
        "verdicts": [v.to_dict() for v in verdicts],
        "inside": inside,
        "scaffold_known": scaffold_known,
        "in_store": bool(inside) or scaffold_known,
        "message": message,
        "design_around": [],
    }
    if inside and want_design_around:
        result["design_around"] = [
            {k: c[k] for k in ("smiles", "transform", "similarity")}
            for c in design_around(text, top_n=8)
        ]
    return result


# ---------------------------------------------------------------------------
# Claim lookup
# ---------------------------------------------------------------------------

def lookup_claim(claim_text: str) -> dict:
    """Is this claim already in the store?

    Matching is by scaffold vocabulary, not by reading the claim. A hit means
    the store holds a claim over the same chemical family, not that it holds
    this claim. Deciding that is the verification problem extract.py exists to
    make visible.
    """
    text = claim_text.strip()
    if not text:
        return {"ok": False, "error": "No claim text given."}

    lowered = text.lower()
    hits = []
    for claim in CLAIMS:
        words = CLAIM_KEYWORDS.get(claim.claim_id, [])
        matched = [w for w in words if w in lowered]
        if matched:
            hits.append({"claim_id": claim.claim_id, "title": claim.title,
                         "core_name": claim.core_name, "core_smarts": claim.core_smarts,
                         "status": claim.status, "expiry": claim.expiry,
                         "matched_on": matched[0],
                         "r_groups": {p: [o.display for o in opts]
                                      for p, opts in claim.r_groups.items()},
                         "provisos": [pv.text for pv in claim.provisos]})

    if hits:
        message = (f"The store holds {len(hits)} claim(s) over the same chemical family "
                   f"({', '.join(h['claim_id'] for h in hits)}). Whether any of them is "
                   f"the claim you pasted is a question only a human reading both can "
                   f"answer.")
    else:
        message = (f"{NOT_IN_STORE} Nothing in the store of {len(CLAIMS)} invented claims "
                   f"matches this scaffold vocabulary. To add it, have Claude draft a "
                   f"structured record and verify it yourself:\n"
                   f"    python extract.py --text \"<claim text>\"\n"
                   f"A drafted record is unverified, and the engine refuses to rule on it "
                   f"until a human says it is right.")

    return {"ok": True, "error": None, "query": text, "in_store": bool(hits),
            "matches": hits, "message": message}


def lookup(text: str) -> dict:
    """Route a query to the molecule or the claim path, by what it looks like."""
    kind = "molecule" if looks_like_smiles(text) else "claim"
    result = lookup_claim(text) if kind == "claim" else lookup_molecule(text)
    result["kind"] = kind
    return result


# ---------------------------------------------------------------------------
# Terminal rendering
# ---------------------------------------------------------------------------

def render(result: dict) -> str:
    if not result.get("ok"):
        return f"  {result.get('error')}"
    out = []
    if result.get("kind") == "claim" or "matches" in result:
        out.append(f"  {result['message']}")
        for h in result.get("matches", []):
            out.append(f"\n  {h['claim_id']}  {h['title']}  [{h['status']}, exp. {h['expiry']}]")
            out.append(f"      core: {h['core_smarts']}")
            for pos, labels in h["r_groups"].items():
                out.append(f"      {pos} ({len(labels)}): {', '.join(labels)}")
            for pv in h["provisos"]:
                out.append(f"      proviso: {pv}")
        return "\n".join(out)

    out.append(f"  {result['smiles']}")
    out.append(f"  {result['message']}\n")
    for v in result["verdicts"]:
        out.append(f"  {v['explain']}")
    if result["design_around"]:
        out.append("\n  Nearest single-step edits that clear every stored claim")
        out.append("  (synthetic accessibility and potency are not assessed):")
        for i, c in enumerate(result["design_around"], 1):
            out.append(f"   {i:2d}. {c['similarity']:.3f}  {c['transform']:<28} {c['smiles']}")
    return "\n".join(out)


BANNER = f"""Markush claim-scope lookup
{DISCLAIMER}
The store holds {len(CLAIMS)} claims. A compound no stored claim covers is not cleared.

Enter a SMILES string, or paste claim text. Blank line or Ctrl-D to quit."""


def interactive() -> int:
    print(BANNER)
    while True:
        try:
            text = input("\n> ").strip()
        except (EOFError, KeyboardInterrupt):
            print()
            return 0
        if not text:
            return 0
        result = lookup(text)
        print(f"\n  [read as {result.get('kind', '?')}]")
        print(render(result))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("query", nargs="?", help="a SMILES string, or claim text with --claim")
    ap.add_argument("--claim", action="store_true", help="treat the query as claim text")
    ap.add_argument("--molecule", action="store_true", help="treat the query as a SMILES string")
    args = ap.parse_args(argv)

    if not args.query:
        return interactive()
    if args.claim:
        result = lookup_claim(args.query); result["kind"] = "claim"
    elif args.molecule:
        result = lookup_molecule(args.query); result["kind"] = "molecule"
    else:
        result = lookup(args.query)
    print(render(result))
    return 0 if result.get("ok") else 1


if __name__ == "__main__":
    sys.exit(main())

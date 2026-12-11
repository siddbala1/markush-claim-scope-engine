"""Draft a structured claim record from Markush claim text, using Claude.

ILLUSTRATIVE ONLY. The claims this is demonstrated on are invented, not real
patents.

This is the first step of the pipeline the engine is built for: a model drafts
the structured claim from patent text, a human verifies it, and only then does
it decide anything. Drafting is the cheap step. Verification is the bottleneck,
and this module is written so that the bottleneck stays visible.

Every record produced here is marked ``verified=False`` and carries the model
name and the date it was drafted. ``engine.check_claim`` refuses to evaluate an
unverified claim unless explicitly told to, so a drafted claim cannot quietly
become a verdict.

Requires an Anthropic API key, taken from the ANTHROPIC_API_KEY environment
variable, or failing that from a ``.env`` file beside this module. No key is
ever committed: ``.env`` is in ``.gitignore``, and no key appears in any
tracked file. See ``.env.example`` for the format.

Usage:
    python extract.py --roundtrip          # redraft the three invented claims
    python extract.py --text "A compound of formula ..."
    python extract.py --file claim.txt
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path
from typing import Optional

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ENV_FILE = Path(__file__).resolve().parent / ".env"

KEY_HELP = ("Set a key one of two ways:\n"
            "    export ANTHROPIC_API_KEY=sk-ant-...        (this shell only)\n"
            "    echo 'ANTHROPIC_API_KEY=sk-ant-...' > .env  (persists; gitignored)\n"
            "Get a key from https://console.anthropic.com -- API access is billed\n"
            "separately from a Claude subscription.")

MODEL = "claude-opus-5"
MAX_TOKENS = 4000

SYSTEM_PROMPT = """\
You convert the text of a Markush patent claim into a structured record.

A Markush claim names a fixed molecular core with variable positions (R1, R2,
...), gives a list of permitted groups for each position, and may add provisos
that exclude particular combinations.

Return ONLY a JSON object, no prose and no code fence, with these keys:

{
  "title":        short descriptive name of the claimed family,
  "core_name":    the scaffold's common name, e.g. "2-anilinopyrimidine",
  "core_display": one sentence describing the scaffold and where each R sits,
  "core_smarts":  SMARTS for the scaffold, with each variable position written
                  as a numbered attachment point [*:1], [*:2], ... matching the
                  R-number. Every core position the claim does not name must be
                  written so it carries no substituent (use explicit aromatic
                  CH, e.g. [cH], where the claim leaves a position open).
  "r_groups":     { "R1": [ option, ... ], ... },
  "provisos":     [ "provided that ...", ... ],
  "notes":        anything in the claim text you could not represent
}

Each option is:
  { "label": "cyclopropyl",
    "smarts": "[#0][CX4H1]1[CH2][CH2]1",
    "open_ended": false }

where [#0] in the SMARTS is the attachment point back to the core, and the
SMARTS must match the group EXACTLY, not merely contain it: "[#0]c1ccccc1" is
phenyl and must not also match 4-fluorophenyl.

For hydrogen as a permitted value, use {"label": "hydrogen", "smarts": "[#1]"}.

For a group the claim defines by a rule rather than a list ("C1-C6 alkyl
optionally substituted with 1-3 halogen"), set "open_ended": true, give the
claim's own wording as "predicate_text", and leave "smarts" empty. Such an
option needs a hand-written predicate before it can be used.

Be conservative. If the claim text is ambiguous, say so in "notes" rather than
guessing. An omission a human can catch is better than a confident error.
"""


@dataclass
class DraftedClaim:
    """A claim record drafted by a model. Not usable until verified by a human."""

    title: str
    core_name: str
    core_display: str
    core_smarts: str
    r_groups: dict
    provisos: list = field(default_factory=list)
    notes: str = ""
    source_text: str = ""
    verified: bool = False
    drafted_by: str = MODEL
    drafted_on: str = field(default_factory=lambda: date.today().isoformat())

    def validation_errors(self) -> list:
        """Mechanical checks. Passing these does NOT mean the claim is correct."""
        errors = []
        core = Chem.MolFromSmarts(self.core_smarts) if self.core_smarts else None
        if core is None:
            errors.append(f"core SMARTS does not parse: {self.core_smarts!r}")
        else:
            mapped = {a.GetAtomMapNum() for a in core.GetAtoms() if a.GetAtomMapNum()}
            for pos in self.r_groups:
                n = int(pos.lstrip("Rr") or 0)
                if n not in mapped:
                    errors.append(f"{pos} has no [*:{n}] attachment point in the core")
        for pos, options in self.r_groups.items():
            if not options:
                errors.append(f"{pos} has no permitted groups")
            for opt in options:
                label = opt.get("label", "?")
                if opt.get("open_ended"):
                    if not opt.get("predicate_text"):
                        errors.append(f"{pos}/{label}: open-ended but no predicate_text")
                    continue
                sma = opt.get("smarts", "")
                if not sma:
                    errors.append(f"{pos}/{label}: no SMARTS")
                elif Chem.MolFromSmarts(sma) is None:
                    errors.append(f"{pos}/{label}: SMARTS does not parse: {sma!r}")
        return errors

    def needs_predicates(self) -> list:
        return [f"{pos}/{o.get('label')}" for pos, opts in self.r_groups.items()
                for o in opts if o.get("open_ended")]

    def to_dict(self) -> dict:
        return {
            "title": self.title, "core_name": self.core_name,
            "core_display": self.core_display, "core_smarts": self.core_smarts,
            "r_groups": self.r_groups, "provisos": self.provisos, "notes": self.notes,
            "verified": self.verified, "drafted_by": self.drafted_by,
            "drafted_on": self.drafted_on, "source_text": self.source_text,
        }

    def summary(self) -> str:
        lines = [
            f"{self.title}",
            f"  drafted by {self.drafted_by} on {self.drafted_on} — "
            f"VERIFIED: {self.verified}",
            f"  core   {self.core_smarts}",
        ]
        for pos, opts in self.r_groups.items():
            labels = ", ".join(o.get("label", "?") for o in opts)
            lines.append(f"  {pos} ({len(opts)}): {labels}")
        for pv in self.provisos:
            lines.append(f"  proviso: {pv}")
        if self.notes:
            lines.append(f"  notes: {self.notes}")
        errs = self.validation_errors()
        lines.append(f"  mechanical checks: {'pass' if not errs else str(len(errs)) + ' problem(s)'}")
        for e in errs:
            lines.append(f"    - {e}")
        needs = self.needs_predicates()
        if needs:
            lines.append(f"  needs a hand-written predicate: {', '.join(needs)}")
        return "\n".join(lines)


class UnverifiedClaimError(RuntimeError):
    """Raised when an unverified drafted claim is used to decide membership."""


# ---------------------------------------------------------------------------
# Finding the key
# ---------------------------------------------------------------------------

def read_env_file(path: Path = ENV_FILE) -> dict:
    """Parse a .env file into a dict. A missing or unreadable file gives {}.

    Deliberately minimal: ``KEY=value`` per line, ``#`` comments, blank lines
    and a leading ``export`` ignored, one layer of surrounding quotes stripped.
    It does not expand variables or run anything, and it never mutates
    ``os.environ`` -- a file in the working directory should not be able to
    change the environment of whatever imported this module.
    """
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return {}
    values = {}
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        if line.startswith("export "):
            line = line[len("export "):]
        name, _, value = line.partition("=")
        name, value = name.strip(), value.strip()
        if len(value) >= 2 and value[0] == value[-1] and value[0] in "\"'":
            value = value[1:-1]
        if name:
            values[name] = value
    return values


def resolve_key(api_key: Optional[str] = None) -> Optional[str]:
    """Find an API key: explicit argument, then environment, then .env file.

    An ``api_key`` that is not None is authoritative, empty string included --
    passing "" means "no key", and must not silently fall through to a key
    found elsewhere and spend money.
    """
    if api_key is not None:
        return api_key or None
    return os.environ.get("ANTHROPIC_API_KEY") or read_env_file().get("ANTHROPIC_API_KEY") or None


def key_source(api_key: Optional[str] = None) -> str:
    """Where the key in use came from, for reporting. Never the key itself."""
    if api_key:
        return "passed in directly"
    if os.environ.get("ANTHROPIC_API_KEY"):
        return "ANTHROPIC_API_KEY in the environment"
    if read_env_file().get("ANTHROPIC_API_KEY"):
        return f"{ENV_FILE.name} file"
    return "nowhere -- no key found"


def draft_claim(claim_text: str, model: str = MODEL, api_key: Optional[str] = None) -> DraftedClaim:
    """Ask Claude to draft a structured record from claim text.

    The result is unverified by construction. Check it against the claim text
    yourself before it is allowed to decide anything.
    """
    key = resolve_key(api_key)
    if not key:
        raise RuntimeError("No ANTHROPIC_API_KEY found.\n" + KEY_HELP)
    try:
        import anthropic
    except ImportError as exc:
        raise RuntimeError("the anthropic package is not installed; "
                           "pip install -r requirements.txt") from exc

    client = anthropic.Anthropic(api_key=key)
    response = client.messages.create(
        model=model,
        max_tokens=MAX_TOKENS,
        system=SYSTEM_PROMPT,
        messages=[{"role": "user", "content": claim_text}],
    )
    raw = "".join(block.text for block in response.content if block.type == "text").strip()
    if raw.startswith("```"):                      # tolerate a fenced reply
        raw = raw.split("```")[1]
        raw = raw[raw.index("{"):] if "{" in raw else raw
    try:
        parsed = json.loads(raw)
    except json.JSONDecodeError as exc:
        raise ValueError(f"model did not return JSON: {exc}\n{raw[:500]}") from exc

    return DraftedClaim(
        title=parsed.get("title", ""),
        core_name=parsed.get("core_name", ""),
        core_display=parsed.get("core_display", ""),
        core_smarts=parsed.get("core_smarts", ""),
        r_groups=parsed.get("r_groups", {}),
        provisos=parsed.get("provisos", []),
        notes=parsed.get("notes", ""),
        source_text=claim_text,
        drafted_by=model,
    )


# ---------------------------------------------------------------------------
# Round-trip check: redraft the three hand-encoded claims from their own text
# ---------------------------------------------------------------------------

ROUNDTRIP_TEXTS = {
    "C1": """A compound of formula I:

    R1-pyrimidin-4-yl, wherein the pyrimidine bears at the 2-position an
    anilino group substituted at the para position by R3, and wherein all
    remaining ring positions are unsubstituted;

    wherein R1 is selected from cyclopropyl, cyclobutyl, isopropyl,
    morpholin-4-yl, piperidin-1-yl, and methyl;

    and R3 is selected from 4-fluorophenyl, 4-chlorophenyl, 4-methylphenyl,
    4-methoxyphenyl, fluoro, chloro, methyl, morpholin-4-yl, and hydrogen.""",

    "C2": """A compound of formula II:

    a 4-aminopyrazolo[3,4-d]pyrimidine bearing R1 on the N1 nitrogen and R2 at
    the 3-position;

    wherein R1 is selected from phenyl, 4-fluorophenyl, 4-chlorophenyl,
    cyclopropyl, methyl, ethyl, and piperidin-1-yl;

    and R2 is selected from phenyl, 4-fluorophenyl, 4-methoxyphenyl,
    pyridin-3-yl, hydrogen, methyl, and amino;

    provided that when R1 is methyl, R2 is not hydrogen; and provided further
    that R1 and R2 are not both aryl.""",

    "C3": """A compound of formula III:

    a quinazoline bearing R1 at the 6-position and, at the 4-position, an
    anilino group substituted at the meta position by R2;

    wherein R1 is selected from C1-C6 alkyl optionally substituted with 1 to 3
    halogen or hydroxy, hydroxy, fluoro, chloro, cyano, morpholin-4-yl, and
    hydrogen;

    and R2 is selected from chloro, fluoro, methyl, cyano, and hydrogen.""",
}


def compare_to_handcoded(claim_id: str, drafted: DraftedClaim) -> list:
    """Report where a drafted record diverges from the hand-encoded claim.

    Divergence is a finding, not a failure. It is the measure of how much
    human verification the drafting step still needs.
    """
    from claims import CLAIMS_BY_ID
    reference = CLAIMS_BY_ID[claim_id]
    findings = []

    if drafted.core_smarts != reference.core_smarts:
        findings.append(f"core SMARTS differs:\n      drafted:   {drafted.core_smarts}"
                        f"\n      reference: {reference.core_smarts}")
        drafted_core = Chem.MolFromSmarts(drafted.core_smarts) if drafted.core_smarts else None
        if drafted_core is None:
            findings.append("drafted core SMARTS does not parse")

    ref_positions = set(reference.r_groups)
    got_positions = set(drafted.r_groups)
    if ref_positions != got_positions:
        findings.append(f"positions differ: drafted {sorted(got_positions)}, "
                        f"reference {sorted(ref_positions)}")

    for pos in sorted(ref_positions & got_positions):
        ref_labels = [o.label for o in reference.r_groups[pos]]
        got_labels = [o.get("label", "?") for o in drafted.r_groups[pos]]
        missing = [l for l in ref_labels if l not in got_labels]
        extra = [l for l in got_labels if l not in ref_labels]
        if missing:
            findings.append(f"{pos}: reference options absent from draft: {missing}")
        if extra:
            findings.append(f"{pos}: draft adds options not in reference: {extra}")

    if len(drafted.provisos) != len(reference.provisos):
        findings.append(f"proviso count differs: drafted {len(drafted.provisos)}, "
                        f"reference {len(reference.provisos)}")

    findings.extend(drafted.validation_errors())
    return findings


def roundtrip(model: str = MODEL) -> int:
    """Redraft all three invented claims and report every divergence."""
    if not resolve_key():
        print("No ANTHROPIC_API_KEY found, so no claim can be drafted and the\n"
              "round-trip check cannot run.\n" + KEY_HELP + "\n"
              "Then retry:\n"
              "    python extract.py --roundtrip", file=sys.stderr)
        return 2

    print(f"Using the key from: {key_source()}. These are billed API calls.")
    print("Round-trip check: redrafting the three invented claims from their own text.")
    print("Divergence here is the point of the exercise, not a failure.\n")
    total = 0
    errors = 0
    drafts = {}
    for claim_id, text in ROUNDTRIP_TEXTS.items():
        print(f"=== {claim_id}")
        try:
            drafted = draft_claim(text, model=model)
        except Exception as exc:
            print(f"  drafting failed: {exc}\n")
            errors += 1
            continue
        drafts[claim_id] = drafted.to_dict()
        print(drafted.summary())
        findings = compare_to_handcoded(claim_id, drafted)
        if findings:
            print(f"  {len(findings)} divergence(s) from the hand-encoded claim:")
            for f in findings:
                print(f"    - {f}")
        else:
            print("  no divergence from the hand-encoded claim")
        total += len(findings)
        print()

    if drafts:
        with open("drafted_claims.json", "w") as fh:
            json.dump(drafts, fh, indent=1)
        print("drafted records written to drafted_claims.json (all verified=False)")
    print(f"\n{total} divergence(s) across {len(drafts)} drafted claim(s)"
          + (f"; {errors} claim(s) could not be drafted at all" if errors else "") + ".")
    print("Every drafted record is unverified. A human must check each against the "
          "claim text before it decides anything.")
    return 1 if errors else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--text", help="claim text to draft from")
    ap.add_argument("--file", help="file containing claim text")
    ap.add_argument("--roundtrip", action="store_true",
                    help="redraft the three invented claims and report divergences")
    ap.add_argument("--model", default=MODEL)
    args = ap.parse_args(argv)

    if args.roundtrip:
        return roundtrip(model=args.model)
    text = args.text or (open(args.file).read() if args.file else None)
    if not text:
        ap.print_help()
        return 2
    try:
        drafted = draft_claim(text, model=args.model)
    except Exception as exc:
        print(f"drafting failed: {exc}", file=sys.stderr)
        return 1
    print(drafted.summary())
    print("\nThis record is UNVERIFIED. Check it against the claim text before use.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

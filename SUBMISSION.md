# Markush Claim-Scope Engine

**The problem.** Drug patents claim families, not molecules: a fixed core with variable
positions, each admitting a list of groups, spanning billions of compounds. Whether a
candidate falls inside one is a question about set membership, but the tools most teams can
reach answer a question about resemblance instead.

**Why that gap matters, in one number.** Measure a compound against the four examples our
first claim draws. Its best match scores 0.370, and screening workflows commonly discard
anything under 0.70, so it reads as clear. The engine puts it inside that claim and names
the reason: both variable positions carry morpholin-4-yl, a group the claim lists outright.
Resemblance said no. Membership said yes.

**What was built.**

- A claim store holding three claim types: a plain list, one with provisos excluding
  particular combinations, one open-ended over unboundedly many molecules.
- A membership check deciding by rule over the molecule in hand, never by listing the
  claimed set, reporting its per-position assignment as reasoning.
- An account of *why* a compound falls outside — impermissible group, or proviso — rather
  than a bare negative.
- A design-around search: 21 structural edits, each product re-checked and ranked.
- `extract.py`, where Claude drafts a claim record from claim text. Drafts are stamped
  unverified and the engine refuses to rule on them until a human signs off.
- A notebook walkthrough and a generated HTML report.

**What it is not.** The three claims were invented and encoded by hand, so nothing here
measures how well claims can be read out of real patents — the part that is actually hard.
Scope is read literally: no equivalents, no salt or tautomer handling. Design-around ranks
on structure alone, silent on whether a molecule can be made. One piece of one stage of a
freedom-to-operate workflow, for counsel to weigh. Not an opinion.

**Claude's role.** Claude Code wrote the implementation. Four substituent-extraction failure
modes that return wrong structures rather than crashing were specified before any extraction
code existed. The rule that unnamed core positions carry hydrogen surfaced mid-build, as a
question about what a claim means by silence; it changes verdicts.

**Attribution.** Problem framing, three-engine architecture and market analysis come from a
draft by Rohan, not included here. Code and implementation are mine.

**Run it.**

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python test_engine.py
.venv/bin/python export.py && .venv/bin/python build.py && open index.html
```

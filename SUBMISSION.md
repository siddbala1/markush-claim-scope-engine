# Markush Claim-Scope Engine

The built report is live at <https://siddbala1.github.io/markush-claim-scope-engine/>.

**The problem.** Drug patents claim families, not molecules: a fixed core with variable
positions, each admitting a list of groups, spanning billions of compounds. Whether a
candidate falls inside one is a membership question. Most accessible tools answer a
resemblance question instead.

**Why that gap matters, in one number.** Measure a compound against the four examples claim
1 draws. Its best match scores 0.370; screening discards anything under 0.70, so it reads
clear. The engine puts it inside that claim and names why: both variable positions
carry morpholin-4-yl, which the claim lists outright. Resemblance said no. Membership said
yes.

**What was built.**

- Eight invented claims across eight scaffolds: plain lists, provisos, two open-ended
  definitions over unbounded sets, and granted, pending and expired status.
- A membership check deciding by rule over the molecule in hand, never by listing the
  claimed set, giving its per-position assignment as reasoning — and, where a compound is
  outside, naming the group or proviso that excluded it.
- A design-around search: 21 structural edits, re-checked and ranked.
- `extract.py`, where Claude drafts a claim record from claim text. Drafts are stamped
  unverified; the engine will not rule on one until a human signs off. Written but never
  run — no API key — so drafting accuracy is untested.
- A lookup, in the terminal or a local web app, for your own molecule or claim text. It
  separates "outside a claim we hold" from "no claim here for this family"; the second is
  not clearance, and says so.

**What it is not.** All eight claims were invented and encoded by hand, so nothing measures
how well claims can be read out of real patents — the part that is actually hard. Scope is
literal: no equivalents, no salt or tautomer handling. Design-around ranks on structure
alone. One piece of one stage of freedom-to-operate work, not an opinion.

**Claude's role.** Claude Code wrote the implementation. Four substituent-extraction failure
modes — wrong structures rather than crashes — were specified before any code was written.
The rule that unnamed core positions carry hydrogen surfaced mid-build, from a question
about what a claim means by silence. It changes verdicts.

**Attribution.** Problem framing, three-engine architecture and market analysis from a
draft by Rohan, not included here. Code and implementation mine.

**Run it.**

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python test_engine.py
.venv/bin/python export.py && .venv/bin/python build.py && open index.html
```

# Markush Claim-Scope Engine

Decides whether a given molecule falls inside a patent claim that covers a whole family of
molecules, and explains the verdict position by position.

## The problem

A drug patent usually does not claim a single molecule. It claims a template: a fixed core
structure with variable positions, where each position admits a list of permitted chemical
groups. This is called a Markush claim. One such claim can cover billions of distinct
compounds, almost none of which are ever drawn or made.

Before a company commits to a drug candidate, it needs to know whether any active patent
covers that compound. A formal freedom-to-operate opinion costs roughly $10,000 to $50,000
and takes weeks of specialist searching.

Most accessible tools answer a different question: which patented compounds resemble this
one. That is not the same question. A claim written as a template can cover a molecule that
looks like none of the examples the patent happens to draw. So a similarity search can come
back with nothing while an active claim covers the compound squarely.

## The demonstration

A query compound is measured against the four compounds the first claim exemplifies. Its
closest similarity to any of them is **0.370** — well below the 0.70 cutoff a screening
workflow would typically use. Every one of those four would be discarded as unrelated.

The engine returns **INSIDE claim 1**, and names the reason: R1 = morpholin-4-yl,
R3 = morpholin-4-yl. Both are groups the claim lists explicitly.

A similarity search misses this compound. The claim covers it.

```
$ .venv/bin/python engine.py "O1CCN(CC1)c1ccnc(Nc2ccc(N3CCOCC3)cc2)n1"
O1CCN(CC1)c1ccnc(Nc2ccc(N3CCOCC3)cc2)n1
  INSIDE C1 (Granted, US, exp. 2032-04-18): R1 = morpholin-4-yl, R3 = morpholin-4-yl
  OUTSIDE C2 (Granted, US, exp. 2034-11-02): core absent (no 4-aminopyrazolo[3,4-d]pyrimidine scaffold)
  OUTSIDE C3 (Pending, US, exp. 2046-03-11 (if granted)): core absent (no 4-anilinoquinazoline scaffold)
```

## What it does

**Membership.** For a molecule and a claim, answers whether the molecule is inside, and
returns the R-group assignment as the explanation.

**The failing constraint.** When a molecule is outside, it names what failed — a substituent
not on the permitted list, a proviso that excludes an otherwise valid combination, or an
absent core. This is a more useful answer than silence.

**Design-around.** Applies 21 medicinal-chemistry edits to a covered compound, runs each
product back through the engine, and ranks those that clear every claim by how close they
stay to the original.

## What it does not do

- **The three claims are invented and hand-encoded.** They are not real patents, and the
  patent numbers are obvious placeholders. Nothing here demonstrates extraction accuracy or
  coverage of a real patent corpus. Reading claims out of patent text and verifying them at
  scale is the actual bottleneck in a working system, and this prototype does not address it.
- Literal scope only. No doctrine of equivalents, no prodrugs, no metabolites.
- No salt, tautomer, or stereochemistry normalization.
- Design-around candidates are ranked by structural similarity alone. Synthetic accessibility
  and retained potency are not assessed. A candidate that clears every claim may be
  unmakeable or inactive.
- Not a legal opinion. These are search results for counsel.

This prototype demonstrates one component of one step of freedom-to-operate work. It is not
freedom-to-operate analysis.

## Quickstart

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python test_engine.py
.venv/bin/python export.py && .venv/bin/python build.py
```

Then:

- Open `index.html` in a browser for the demo report.
- Run the walkthrough: `.venv/bin/jupyter notebook notebook.ipynb`
- Test a single compound: `.venv/bin/python engine.py "CC(C)c1ccnc(Nc2ccc(F)cc2)n1"`

`index.html` and `demo_data.json` are generated output and are not committed. Run `export.py`
then `build.py` to produce them; `build.py` will tell you if the data file is missing.

**RDKit install note.** If `pip install rdkit` fails on your platform, use conda instead:
`conda install -c conda-forge rdkit`. Built and verified against RDKit 2025.09.2 on macOS,
Python 3.9.6.

## Results

After installing, these are the numbers a working setup produces.

| Check | Expected |
|---|---|
| `test_engine.py` | 13/13 membership cases pass, exits 0 |
| Blind spot, best similarity to the four exemplified compounds | 0.370 (below the 0.70 cutoff) |
| Blind spot, engine verdict | INSIDE claim 1, R1 = R3 = morpholin-4-yl |
| Design-around from the claim-1 lead | 8 candidates reported, best 0.895 (cyclopropyl → cyclopentyl) |
| `export.py`, compounds cmp1–cmp5 | inside 1, 1, 0, 1, 0 claims respectively |

## How it works

`check_claim(smiles, claim)` in `engine.py` is the entry point. Five stages:

1. Match the claim's core against the molecule, keeping every symmetry-distinct mapping — a
   core can sit on a molecule more than one way.
2. For each mapping and each variable position, cut out the substituent actually present.
3. Test each substituent against that position's permitted list. A fragment must *be* the
   permitted group, not merely contain it.
4. Confirm nothing extra sits on the core at a position the claim does not name.
5. Evaluate the provisos over the resulting assignment.

The first mapping that satisfies all five is the verdict, and its assignment is the
explanation. If none does, the most informative failure is reported.

Nothing is ever enumerated. Claim 3's R1 is an open-ended definition — "C₁–C₆ alkyl
optionally substituted with 1–3 halogen or hydroxy" — whose member set is unbounded, yet
membership in it is still decided by a rule applied to the one molecule in hand.

## Scope decisions

**Unnamed core positions are hydrogen.** Any position on the core that the claim does not
name is required to carry hydrogen. This is a reading of claim scope, not an implementation
detail, and it changes verdicts. Without it, a compound carrying an extra substituent on the
core would be wrongly reported as inside, and claim 3's R2 could be read off the wrong ring
position, producing a correct-looking verdict with the wrong explanation. This rule was added
during the build; it is not in the original specification.

**Three claim types, each exercising a different hard case:**

| Claim | Type | What it exercises |
|---|---|---|
| C1 | Plain list, no provisos | Core matching and fragment-vs-group comparison |
| C2 | Inter-position provisos | Combinations excluded even when every substituent is permitted |
| C3 | Open-ended group, pending | Membership in an unbounded set, decided by rule |

C3 is also marked pending rather than granted, because legal status belongs to the individual
claim, not the patent. The active claim is the unit of analysis.

## Repository layout

| File | Role |
|---|---|
| `claims.py` | The three invented claims as structured records |
| `engine.py` | Membership check; `check_claim` is the entry point |
| `design_around.py` | 21 medicinal-chemistry edits, filtered through the engine |
| `test_engine.py` | 13 membership cases, the blind-spot proof, design-around check |
| `export.py` | Runs the engine over 5 demo compounds → `demo_data.json` |
| `build.py` | Injects that data into `page_shell.html` → `index.html` |
| `page_shell.html` | Report template with a `__DATA__` placeholder |
| `notebook.ipynb` | Walkthrough with structure drawings, outputs saved |
| `requirements.txt` | RDKit, Jupyter, matplotlib |
| `BUILD_SPEC.md` | The specification this prototype was built from |

## Attribution

The problem framing, the three-engine architecture, and the market analysis come from a draft
written by Rohan. That draft is not included in this repository.

The code and the implementation in this repository are mine.

## Built with Claude

The engine was built with Claude Code. Two things came out of that collaboration that are
worth naming specifically, because they are in the code rather than in the process.

The substituent-extraction routine has four failure modes that all produce plausible-looking
wrong answers rather than crashes — the matched atom is the first atom *of* the substituent
rather than the core position it hangs from; rebuilding a fragment by copying atoms loses
aromaticity perception, so cyclopropyl comes out as a malformed string; bonding the
attachment dummy to every neighbour fabricates a ring; and explicit hydrogens left in place
corrupt every atom count. These were identified and written into the specification before the
extraction code was written, rather than being rediscovered through debugging.

The hydrogen rule in the Scope decisions section above came out of the build itself. It was
not in the specification. It surfaced as a question about what an unnamed core position
means, and it turned out to change verdicts.

## License

MIT. See [LICENSE](LICENSE).

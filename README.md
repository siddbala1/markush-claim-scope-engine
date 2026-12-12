# Markush Claim-Scope Engine

Decides whether a given molecule falls inside a patent claim that covers a whole family of
molecules, and explains the verdict position by position. Eight invented claims, a lookup
for your own molecule or claim text, and a design-around search.

**[Open the live report](https://siddbala1.github.io/markush-claim-scope-engine/)** to see all of
it without installing anything. The lookup app is a local Python server, so that part runs on your
own machine; the instructions are below.

[![Every demo compound against every claim, with a readout of the claim store](docs/images/report-overview.png)](https://siddbala1.github.io/markush-claim-scope-engine/)

The compound below scores 0.370 against the four examples the first claim draws. A screen set at
0.70 discards it. The claim covers it squarely, and the engine names the two groups that put it
there.

![A query compound whose best similarity to any drawn example is 0.370, and which the engine still places inside claim 1](docs/images/blind-spot.png)

The same engine, run against a molecule you paste in yourself:

![The lookup app reporting that a pasted molecule is inside 1 of 8 stored claims, with a row per claim](docs/images/lookup.png)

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

**Lookup, for your own input.** `search.py` and `serve.py` take a molecule as SMILES or the
text of a claim. If no stored claim covers the molecule, the answer distinguishes two cases
that look identical in most tools: the engine knows this chemical family and the compound
falls outside it, or the store has no claim for this family at all and the question was
never really asked. The second reports plainly that the claim is not in the database yet.

**Claim drafting.** `extract.py` has Claude draft a structured claim record from claim text.
Drafts are stamped unverified, and the engine refuses to rule on an unverified claim unless
told to explicitly. **This path has not been run.** No Anthropic API key was available while
building the prototype, so the drafting itself is untested: the code is written and the
machinery around it — validation of a drafted record, and divergence reporting against the
hand-encoded claims — is covered by the test suite using hand-written fixtures, but no claim
in this repository has ever been drafted by a model. `extract.py --roundtrip` exits with an
error rather than a result when no key is set. What Claude's drafting accuracy actually is,
on these claims or any others, is an open question this repository does not answer.

To run it, put a key in the environment or in a `.env` file beside `extract.py`:

```bash
cp .env.example .env        # then edit it, or:
echo 'ANTHROPIC_API_KEY=sk-ant-...' > .env
.venv/bin/python extract.py --roundtrip
```

`.env` is gitignored and never committed; `.env.example` is committed and holds no key. The
environment variable wins over the file when both are set, and the round-trip prints which
of the two it used. API access is billed separately from a Claude subscription — a
subscription does not include it. Keys come from <https://console.anthropic.com>.

## What it does not do

- **All eight claims are invented and hand-encoded.** They are not real patents, and the
  patent numbers are obvious placeholders. The store is larger than it was, but a larger
  invented store is still an invented store: nothing here demonstrates extraction accuracy or
  coverage of a real patent corpus. Reading claims out of patent text and verifying them at
  scale is the actual bottleneck in a working system, and this prototype does not address it.
- **A compound no stored claim covers has not been cleared.** With eight claims, almost every
  real molecule falls outside all of them, and that fact carries no information. The lookup
  says so rather than letting the negative read as a result.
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
- Look up your own molecule or claim in a browser: `.venv/bin/python serve.py`, then open
  <http://127.0.0.1:8000>. It binds to localhost only, and serves the demo report at
  `/report` once `index.html` has been generated.
- Or from the terminal: `.venv/bin/python search.py` for a prompt, or
  `.venv/bin/python search.py "CC(C)c1ccnc(Nc2ccc(F)cc2)n1"`
- Run the walkthrough: `.venv/bin/jupyter notebook notebook.ipynb`
- Test a single compound against every claim: `.venv/bin/python engine.py "<SMILES>"`
- Draft a claim record with Claude: `.venv/bin/python extract.py --roundtrip`. This needs
  a key in `ANTHROPIC_API_KEY` or in a `.env` file, and makes paid API calls. It has not
  been run; see "Claim drafting" above.

`index.html` and `demo_data.json` are generated output and are not committed. Run `export.py`
then `build.py` to produce them; `build.py` will tell you if the data file is missing. The copy
under `docs/` is committed, because that is what GitHub Pages serves; refresh it after a change
with `.venv/bin/python build.py --out docs/index.html`.

**RDKit install note.** If `pip install rdkit` fails on your platform, use conda instead:
`conda install -c conda-forge rdkit`. Built and verified against RDKit 2025.09.2 on macOS,
Python 3.9.6.

## Results

After installing, these are the numbers a working setup produces.

| Check | Expected |
|---|---|
| `test_engine.py` | 61/61 checks pass, exits 0 |
| — of which the core membership cases | 13/13 |
| Blind spot, best similarity to the four exemplified compounds | 0.370 (below the 0.70 cutoff) |
| Blind spot, engine verdict | INSIDE claim 1, R1 = R3 = morpholin-4-yl |
| Design-around from the claim-1 lead | 8 candidates reported, best 0.895 (cyclopropyl → cyclopentyl) |
| `export.py`, compounds cmp1–cmp11 | inside 1, 1, 0, 1, 0, 1, 1, 1, 0, 1, 0 claims respectively |

The blind-spot and design-around numbers are unchanged from when the store held three
claims. Adding five more claims did not disturb them, which is the point of keeping them in
the suite.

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
membership in it is still decided by a rule applied to the one molecule in hand. Claims 5
and 8 carry a second such definition, over saturated rings.

Across the eight claims this is 120 listed group options and 434 permitted combinations of
option labels, three of which stand for unbounded sets of molecules. The engine evaluates
none of them.

## Scope decisions

**Unnamed core positions are hydrogen.** Any position on the core that the claim does not
name is required to carry hydrogen. This is a reading of claim scope, not an implementation
detail, and it changes verdicts. Without it, a compound carrying an extra substituent on the
core would be wrongly reported as inside, and claim 3's R2 could be read off the wrong ring
position, producing a correct-looking verdict with the wrong explanation. This rule was added
during the build; it is not in the original specification.

**Eight claims, each exercising something different:**

| Claim | Scaffold | Status | What it exercises |
|---|---|---|---|
| C1 | 2-anilinopyrimidine | Granted, US | Plain list; core matching and fragment-vs-group comparison |
| C2 | 4-aminopyrazolo[3,4-d]pyrimidine | Granted, US | Two inter-position provisos |
| C3 | 4-anilinoquinazoline | Pending, US | Open-ended alkyl definition, unbounded member set |
| C4 | 1,3-diaryl urea | Granted, US | A proviso on an unrelated scaffold |
| C5 | 2-aminothiazole-5-carboxamide | Granted, EP | A second open-ended definition, over rings; non-US |
| C6 | benzimidazole | **Expired**, US | Status as part of the answer |
| C7 | indole-3-carboxamide | Pending, US | Two provisos at once |
| C8 | benzenesulfonamide | Granted, JP | A wide, shallow claim on a very common scaffold |

Legal status belongs to the individual claim, not the patent, so it is stored per claim. C6
is expired: a compound inside it is inside it, and free to practise. Reporting the verdict
and the status separately is deliberate — collapsing them would throw away the distinction
between "not covered" and "covered by something that has lapsed".

## Repository layout

| File | Role |
|---|---|
| `claims.py` | The eight invented claims as structured records |
| `engine.py` | Membership check; `check_claim` is the entry point |
| `design_around.py` | 21 medicinal-chemistry edits, filtered through the engine |
| `test_engine.py` | 61 checks: membership, the unverified-claim guard, lookup, drafting machinery, API-key resolution, blind spot, design-around |
| `search.py` | Lookup for your own molecule or claim text |
| `serve.py` | The same lookup as a local web app, standard library only |
| `extract.py` | Claude drafts a claim record from claim text; drafts are unverified, and this path is unrun |
| `export.py` | Runs the engine over 11 demo compounds → `demo_data.json` |
| `build.py` | Injects that data into `page_shell.html` → `index.html` |
| `page_shell.html` | Report template with a `__DATA__` placeholder |
| `docs/` | The built report as GitHub Pages serves it, plus the README screenshots |
| `notebook.ipynb` | Walkthrough with structure drawings, outputs saved |
| `requirements.txt` | RDKit, Jupyter, matplotlib |
| `.env.example` | Template for the `.env` holding an API key; holds no key itself |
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

## Adding to the claim store

Claims live in `claims.py` as `Claim` records. Adding one by hand means writing the core
SMARTS with numbered attachment points, the permitted-group list per position, and any
provisos as callables over the label assignment. `extract.py` can draft that record from
claim text with Claude, but a drafted record arrives `verified=False` and the engine will
not rule on it until a human has checked it against the text and said so. That refusal is
deliberate: drafting is easy and verification is not, and the gap between them is where a
tool like this would do real damage if it pretended otherwise.

## License

MIT. See [LICENSE](LICENSE).

# Markush Claim-Scope Engine — build spec

Save this as `BUILD_SPEC.md` in an empty directory, open Claude Code there, and
paste the prompt in the first section.

---

## The prompt

> Read `BUILD_SPEC.md` in this directory and build what it describes: a working
> prototype of a Markush claim-scope engine, in Python with RDKit, plus a Jupyter
> notebook that walks through it and a single-page HTML report.
>
> Build it in this order, and get each stage passing before moving on: claim store,
> membership engine, design-around search, test suite, notebook, HTML page.
>
> The spec's "Known traps" section lists four bugs that cost real time on a previous
> build of this. Read that section before writing the extraction code — do not
> rediscover them.
>
> The claims in this prototype are invented, not real patents. Keep that statement
> in the module docstrings, the notebook, and the HTML footer.

---

## What this is

Pharmaceutical patents claim **regions** of chemical space, not points. A Markush
claim is a fixed molecular core with variable positions R₁…Rₖ, each defined by a
list of allowed groups, often with provisos. One claim can cover 10¹⁰ compounds or
more.

Freedom-to-operate asks: **is compound x inside any active claim?** Most tools
instead answer "which patented compounds look most like x," which is a different
question with a different answer. A genus can cover a molecule that resembles none
of its drawn examples.

This prototype answers the membership question directly, and explains every verdict
at the level of individual R-groups.

**What it proves:** the membership logic, proviso handling, open-ended group
handling, and the explanation format, on real chemical structures.

**What it does not prove:** anything about extraction accuracy or coverage. The
claims here are hand-encoded. In a real system, extracting and verifying claims at
scale is the bottleneck, and this prototype does not address it.

---

## Dependencies

```
rdkit>=2024.3.1
jupyter
```

Nothing else. No web framework, no database.

---

## File layout

```
claims.py          # the claim store: 3 claims as constraint programs
engine.py          # membership: is x inside claim M, and why
design_around.py   # nearest compounds outside every claim
export.py          # runs the engine over demo compounds -> demo_data.json
test_engine.py     # 13 membership cases + blind-spot proof + design-around
build.py           # injects demo_data.json into page_shell.html -> index.html
page_shell.html    # HTML template with a __DATA__ placeholder
notebook.ipynb     # the walkthrough
```

---

## 1. Claim representation (`claims.py`)

Each claim is a dataclass, not code:

```python
@dataclass
class Claim:
    claim_id: str
    patent: str
    claim_number: int
    title: str
    core_smarts: str        # scaffold, attachment points as [*:1], [*:2], ...
    core_display: str       # plain-English description of the scaffold
    r_groups: dict          # "R1" -> list[RGroupOption]
    provisos: list          # list[Proviso]
    status: str             # "Granted" | "Pending"
    jurisdiction: str
    expiry: str
    note: str
```

```python
@dataclass
class RGroupOption:
    label: str              # "cyclopropyl"
    smarts: str             # "[CX4H]1[CX4H2][CX4H2]1"
    open_ended: bool = False
    predicate: Callable | None = None      # used when open_ended
    predicate_text: str = ""

@dataclass
class Proviso:
    text: str               # "provided that when R1 is methyl, R2 is not hydrogen"
    check: Callable         # (assignment: dict[str,str]) -> bool; True = satisfied
```

Legal status lives on the claim, because the **active claim** is the unit of
analysis, not the patent.

### The three claims

Each one exercises a different hard case. Build all three; they are the test
surface.

**Claim 1 — plain Markush, no provisos.** 2-anilino-4-substituted pyrimidine, the
textbook kinase hinge-binder scaffold.

- `core_smarts`: `[*:1]c1ccnc(Nc2ccc([*:3])cc2)n1`
- R1 (6 options): cyclopropyl, cyclobutyl, isopropyl, morpholin-4-yl, piperidin-1-yl, methyl
- R3 (9 options): 4-fluorophenyl, 4-chlorophenyl, 4-methylphenyl, 4-methoxyphenyl, fluoro, chloro, methyl, morpholin-4-yl, hydrogen
- Granted, US, expires 2032-04-18

**Claim 2 — inter-position provisos.** 4-aminopyrazolo[3,4-d]pyrimidine, a
BTK-inhibitor-like scaffold.

- `core_smarts`: `[*:1]n1nc([*:2])c2c1ncnc2N`
- R1 (7): phenyl, 4-fluorophenyl, 4-chlorophenyl, cyclopropyl, methyl, ethyl, piperidin-1-yl
- R2 (7): phenyl, 4-fluorophenyl, 4-methoxyphenyl, pyridin-3-yl, hydrogen, methyl, amino
- Proviso A: when R1 is methyl, R2 is not hydrogen
- Proviso B: R1 and R2 are not both aryl
- Granted, US, expires 2034-11-02

The provisos carve holes out of the 7×7 grid. A tool that ignores them
over-reports coverage.

**Claim 3 — open-ended group, pending.** 4-anilinoquinazoline.

- `core_smarts`: `[*:1]c1ccc2ncnc(Nc3cccc([*:2])c3)c2c1`
- R1 (7): **"C₁–C₆ alkyl optionally substituted with 1–3 halogen or hydroxy"** (open-ended), hydroxy, fluoro, chloro, cyano, morpholin-4-yl, hydrogen
- R2 (5): chloro, fluoro, methyl, cyano, hydrogen
- Pending, US, expires 2046-03-11 if granted

The open-ended predicate, over the extracted fragment:

```python
def _is_optionally_substituted_alkyl(mol) -> bool:
    # acyclic sp3 carbons only, 1..6 of them
    # halogen (F/Cl/Br/I) or hydroxy decorations only, at most 3 total
    # any other heteroatom, any ring, any aromatic atom -> False
```

This set is unbounded in distinct molecules but still **decidable**. That is the
whole point: membership is answered by a rule, never by writing out the set.

---

## 2. Membership engine (`engine.py`)

The one question: is compound x inside claim M?

```
check_claim(smiles, claim) -> Verdict
```

Algorithm, with no enumeration anywhere:

1. `Chem.AddHs(mol)` — **before** matching. Hydrogen is a real R-group value in
   these claims, and a `[*:n]` atom cannot bind an implicit H.
2. Match `core_smarts` against the molecule. `GetSubstructMatches(..., uniquify=True)`
   returns every symmetry-distinct mapping; the core can sit on a molecule more
   than one way, so iterate all of them.
3. For each mapping, for each position: extract the substituent actually present,
   and test it against that position's allowed list.
4. If every position matches, evaluate the provisos over the assignment.
5. First mapping that satisfies everything → **INSIDE**, and that assignment is the
   explanation. If none does, report the most informative failure.

`Verdict` carries: `inside`, `assignment` (dict), `reason` (why it's out),
`core_matched`, plus the claim's status / jurisdiction / expiry. Give it an
`explain()` method returning one readable line.

### Failure-reason ranking

Different core mappings fail for different reasons, and the one you report is what
the user reads. Rank them and keep the best:

| Rank | Failure | Example |
|---|---|---|
| 2 | Proviso excluded a valid assignment | "substituents fit the lists (R1 = methyl, R2 = hydrogen), but the claim excludes this combination: …" |
| 1 | A real substituent was rejected | "R1 is C(C)(C)C, which is not among the allowed groups (…)" |
| 0 | Position read as hydrogen | least informative — a different mapping usually explains it better |

Without this, a tert-butyl compound reports "R1 is hydrogen," which is true of one
mapping and useless to the reader.

### Fragment-vs-group matching

A fragment must **be** the group, not merely contain it — otherwise
4-fluorophenyl passes as "phenyl." Compare heavy-atom counts (excluding the dummy)
before `HasSubstructMatch`.

---

## 3. Design-around (`design_around.py`)

```
design_around(smiles, claims, top_n=8) -> list[dict]
```

Apply a library of medicinal-chemistry transformations as reaction SMARTS, run
every product back through the membership engine, keep the ones outside **all**
claims, rank by Tanimoto similarity (Morgan, radius 2, 2048 bits) to the parent.

About 20 transforms is enough. Cover: halogen swaps, halogen→methyl, halogen→H,
add methyl/fluoro/nitrile to an aromatic CH, ring expansions (cyclopropyl→
cyclopentyl, cyclopropyl→tert-butyl, isopropyl→tert-butyl), methyl→ethyl,
methyl→CF₃, phenyl→pyridinyl, alkyl→hydroxyalkyl, morpholine→thiomorpholine/
piperazine/azetidine, CF₃→cyclopropyl/methoxy/phenyl.

Deduplicate by canonical SMILES before returning — symmetric sites yield the same
product twice. Note that the *same transform at two different positions* gives two
genuinely different molecules; keep both.

**State plainly in the output that synthetic accessibility and retained potency are
not assessed.** A candidate outside every claim may be unmakeable or inactive.

---

## 4. Test suite (`test_engine.py`)

Three groups. `sys.exit(failure_count)` at the end so CI can fail.

**Membership — 13 cases, all must pass:**

| Claim | Case | Expected |
|---|---|---|
| 1 | cyclopropyl + 4-fluorophenyl | inside |
| 1 | isopropyl + fluoro | inside |
| 1 | morpholino + 4-methoxyphenyl | inside |
| 1 | tert-butyl at R1 | outside, R1 not in list |
| 1 | aspirin | outside, core absent |
| 2 | phenyl + hydrogen | inside |
| 2 | cyclopropyl + pyridin-3-yl | inside |
| 2 | R1 methyl, R2 hydrogen | outside, **proviso A** |
| 2 | R1 and R2 both aryl | outside, **proviso B** |
| 3 | R1 = CF₃ | inside, open-ended |
| 3 | R1 = 2-hydroxyethyl | inside, open-ended |
| 3 | R1 = phenyl | outside, not alkyl |
| 3 | R1 = heptyl | outside, exceeds C₆ |

**Blind-spot proof — the argument of the whole project, made numeric.**

Four "exemplified" compounds stand in for the compounds the patent actually draws:

```
C1CC1c1ccnc(Nc2ccc(-c3ccc(F)cc3)cc2)n1
CC(C)c1ccnc(Nc2ccc(F)cc2)n1
Cc1ccnc(Nc2ccc(Cl)cc2)n1
C1CCC1c1ccnc(Nc2ccc(C)cc2)n1
```

Query: `O1CCN(CC1)c1ccnc(Nc2ccc(N3CCOCC3)cc2)n1`

Assert: best Tanimoto to any example is **below 0.70** (a typical screening cutoff),
**and** the engine returns INSIDE claim 1 with R1 = morpholin-4-yl,
R3 = morpholin-4-yl. On the reference build the similarity is **0.370**.

This is the single most useful number in the prototype. A similarity search reports
no hit; the claim covers the compound squarely.

**Design-around:** from the claim-1 lead compound, assert at least one candidate
comes back clear. Reference build: cyclopropyl→cyclopentyl at 0.895.

---

## 5. Notebook (`notebook.ipynb`)

A walkthrough, not a dump of the test suite. Sections:

1. **The problem** — markdown. Claims are regions; tools search for points.
2. **A claim as a constraint program** — print claim 1's core, R-group lists, and
   the combination count. Draw the core with `Chem.Draw.MolToImage`.
3. **One membership check, step by step** — take the claim-1 lead compound and show
   each stage separately: the core match indices, the fragment extracted at each
   position (draw them), the matched option, the proviso check, the verdict.
   This is the cell that teaches the algorithm.
4. **Provisos** — run both claim-2 proviso cases, show the explanation.
5. **Open-ended groups** — run CF₃, 2-hydroxyethyl, phenyl, heptyl against claim 3.
6. **The blind spot** — compute the similarity table against the four exemplified
   compounds, draw the grid with `Draw.MolsToGridImage`, then show the engine
   verdict. Plot the similarities as a bar chart with the 0.70 cutoff marked.
7. **Design-around** — grid image of the ranked candidates with similarity captions.

Use `Draw.MolsToGridImage` with legends throughout; the structures carry the
argument better than the SMILES do.

---

## 6. HTML report (`page_shell.html` + `export.py` + `build.py`)

`export.py` runs the engine over five demo compounds and writes `demo_data.json`:

| id | Compound | Demonstrates |
|---|---|---|
| cmp1 | `C1CC1c1ccnc(Nc2ccc(-c3ccc(F)cc3)cc2)n1` | inside a granted claim |
| cmp2 | `O1CCN(CC1)c1ccnc(Nc2ccc(N3CCOCC3)cc2)n1` | the similarity blind spot |
| cmp3 | `Cn1nc([H])c2c1ncnc2N` | a proviso exclusion |
| cmp4 | `FC(F)(F)c1ccc2ncnc(Nc3cccc(Cl)c3)c2c1` | open-ended group, pending claim |
| cmp5 | `CC(C)(C)c1ccnc(Nc2ccc(F)cc2)n1` | clear of all three |

For each: all three verdicts, `best_similarity_to_examples`, and design-around
results when it's covered.

`build.py` reads `page_shell.html`, replaces a `__DATA__` placeholder inside a
`<script type="application/json">` tag with the compact JSON, and writes
`index.html`. Escape `</script>` in the payload. Keep this as a real script — on
the previous build this step lived only in shell history and the generated files
couldn't be reproduced.

The page itself: a claim-store panel (three cards, one per claim, showing R-group
counts, combination count, provisos, legal status), a blind-spot panel with the
similarity bar and the 0.70 cutoff marked, and a collapsible report per compound
with per-claim verdicts and the design-around table. Plain, dense, readable in
light and dark. The footer must say: **search results for counsel, not a legal
opinion**, claims are illustrative, literal scope only, no equivalents, no salt or
tautomer normalization, no coverage guarantee.

---

## Known traps

These four cost real debugging time on the reference build. Read before writing
`_extract_substituent`.

**1. `[*:n]` binds the first atom OF the substituent, not the scaffold position it
hangs from.**

This is the one that wastes the most time, because the code looks correct. In
`[*:1]c1ccnc(...)n1` matched against a cyclopropyl-bearing pyrimidine, the atom
bound by `[*:1]` is a cyclopropyl carbon — part of the substituent. So:

```python
# subst_idx is the matched [*:n] atom = first atom of the substituent
core = set(match_idxs) - {subst_idx}
anchors = [nb.GetIdx() for nb in mol.GetAtomWithIdx(subst_idx).GetNeighbors()
           if nb.GetIdx() in core]
if len(anchors) != 1:
    return None, False   # fused or spiro to the core: not an R-group
```

Treating the matched atom as the anchor and walking outward from it drops the first
atom of every substituent.

**2. Build the fragment by deletion, not by construction.**

Copying atoms into a fresh `RWMol` loses ring-closure and aromaticity perception —
cyclopropyl comes out as the string `1CC1`. Instead copy the whole molecule, add
the dummy, then `RemoveAtom` everything not in the keep set. RDKit's perception
survives.

**3. Bond the dummy atom to exactly one seed.**

Bonding it to every neighbour fabricates a ring: a ring substituent comes out as
`*1CC1` with the dummy inside the ring, and an aromatic one as `Fc1cc*cc1`. One
attachment point only; reject anything bonded to the core at two places.

**4. `RemoveHs` on the extracted fragment.**

The molecule carries explicit Hs from step 1 of the algorithm. Fold them back in
before comparing atom counts or printing SMILES, or every count is wrong. Do the
same in the design-around canonicalizer, where `[H]`-producing transforms otherwise
leave explicit hydrogens in the output SMILES.

---

## Reference results

The build is correct when:

- 13/13 membership tests pass
- blind-spot best similarity ≈ **0.370**, below the 0.70 cutoff, engine returns
  INSIDE claim 1 with R1 = morpholin-4-yl, R3 = morpholin-4-yl
- design-around from cmp1 returns ≥ 3 candidates, best ≈ **0.895**
  (cyclopropyl→cyclopentyl)
- `export.py` reports: cmp1 inside 1, cmp2 inside 1, cmp3 inside 0, cmp4 inside 1,
  cmp5 inside 0

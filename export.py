"""Run the engine over the demo compounds and write demo_data.json.

ILLUSTRATIVE ONLY. The claims are invented, not real patents.
"""

import json
from datetime import date

from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

import claims as claims_mod
from claims import CLAIMS
from design_around import CAVEAT, design_around, similarity
from engine import check_all

EXEMPLIFIED = [
    "C1CC1c1ccnc(Nc2ccc(-c3ccc(F)cc3)cc2)n1",
    "CC(C)c1ccnc(Nc2ccc(F)cc2)n1",
    "Cc1ccnc(Nc2ccc(Cl)cc2)n1",
    "C1CCC1c1ccnc(Nc2ccc(C)cc2)n1",
]
CUTOFF = 0.70

DEMO = [
    ("cmp1", "C1CC1c1ccnc(Nc2ccc(-c3ccc(F)cc3)cc2)n1", "Inside a granted claim"),
    ("cmp2", "O1CCN(CC1)c1ccnc(Nc2ccc(N3CCOCC3)cc2)n1", "The similarity blind spot"),
    ("cmp3", "Cn1nc([H])c2c1ncnc2N", "A proviso exclusion"),
    ("cmp4", "FC(F)(F)c1ccc2ncnc(Nc3cccc(Cl)c3)c2c1", "Open-ended group, pending claim"),
    ("cmp5", "CC(C)(C)c1ccnc(Nc2ccc(F)cc2)n1", "Clear of every stored claim"),
    ("cmp6", "Clc1ccc(NC(=O)Nc2cccc(C(F)(F)F)c2)cc1", "A second granted family (urea)"),
    ("cmp7", "Cc1ccccc1Nc1ncc(C(=O)NC2CCOCC2)s1", "Open-ended ring group, EP claim"),
    ("cmp8", "Cn1c(C2CC2)nc2ccccc21", "Inside an EXPIRED claim"),
    ("cmp9", "[H]n1cc(C(=O)NC)c2ccccc21", "Proviso exclusion on a pending claim"),
    ("cmp10", "Cc1ccc(S(=O)(=O)NC2CC2)cc1", "A wide, shallow claim (JP)"),
    ("cmp11", "CC(=O)Oc1ccccc1C(=O)O", "No claim in the store for this scaffold"),
]


def svg(smiles: str, w: int = 260, h: int = 180) -> str:
    mol = Chem.MolFromSmiles(smiles)
    d = rdMolDraw2D.MolDraw2DSVG(w, h)
    opts = d.drawOptions()
    opts.clearBackground = False
    opts.bondLineWidth = 1.5
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    text = d.GetDrawingText()
    return text[text.index("<svg"):]           # drop the XML declaration


def claim_record(c):
    return {
        "claim_id": c.claim_id,
        "patent": c.patent,
        "claim_number": c.claim_number,
        "title": c.title,
        "core_smarts": c.core_smarts,
        "core_display": c.core_display,
        "r_groups": {p: [o.display for o in opts] for p, opts in c.r_groups.items()},
        "option_counts": c.option_counts(),
        "raw_combinations": c.raw_combinations(),
        "label_combinations": c.label_combinations(),
        "open_ended": c.has_open_ended,
        "provisos": [pv.text for pv in c.provisos],
        "status": c.status,
        "jurisdiction": c.jurisdiction,
        "expiry": c.expiry,
        "note": c.note,
    }


def main():
    blind_query = DEMO[1][1]
    blind = {
        "query": Chem.MolToSmiles(Chem.MolFromSmiles(blind_query)),
        "query_svg": svg(blind_query),
        "cutoff": CUTOFF,
        "examples": [{"smiles": e, "similarity": round(similarity(blind_query, e), 3),
                      "svg": svg(e, 220, 150)} for e in EXEMPLIFIED],
    }
    blind["best"] = max(x["similarity"] for x in blind["examples"])
    blind["verdict"] = next(v.to_dict() for v in check_all(blind_query) if v.claim_id == "C1")

    compounds = []
    for cid, smi, demonstrates in DEMO:
        verdicts = check_all(smi)
        covered = [v.claim_id for v in verdicts if v.inside]
        rec = {
            "id": cid,
            "smiles": Chem.MolToSmiles(Chem.MolFromSmiles(smi)),
            "input_smiles": smi,
            "demonstrates": demonstrates,
            "svg": svg(smi),
            "verdicts": [v.to_dict() for v in verdicts],
            "inside_count": len(covered),
            "inside_claims": covered,
            "best_similarity_to_examples": round(max(similarity(smi, e) for e in EXEMPLIFIED), 3),
            "design_around": [],
        }
        if covered:
            rec["design_around"] = [
                {"smiles": c["smiles"], "transform": c["transform"],
                 "similarity": c["similarity"], "svg": svg(c["smiles"], 260, 120)}
                for c in design_around(smi, top_n=8)
            ]
        compounds.append(rec)

    data = {
        "generated": date.today().isoformat(),
        "disclaimer": claims_mod.DISCLAIMER,
        "design_around_caveat": CAVEAT,
        "claims": [claim_record(c) for c in CLAIMS],
        "blind_spot": blind,
        "compounds": compounds,
    }
    with open("demo_data.json", "w") as f:
        json.dump(data, f, indent=1, ensure_ascii=False)

    print("wrote demo_data.json")
    for c in compounds:
        inside = ", ".join(c["inside_claims"]) or "-"
        print(f"  {c['id']} inside {c['inside_count']} ({inside})  "
              f"best sim to examples {c['best_similarity_to_examples']:.3f}  "
              f"design-around {len(c['design_around'])}")


if __name__ == "__main__":
    main()

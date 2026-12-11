"""Local web app: type a molecule or a claim, get a verdict.

ILLUSTRATIVE ONLY. The claim store holds invented claims, not real patents.
Nothing this serves is a clearance or a legal opinion.

Standard library only — no web framework. Binds to 127.0.0.1, so it is
reachable from this machine and nowhere else.

Usage:
    python serve.py                 # then open http://127.0.0.1:8000
    python serve.py --port 9000
"""

from __future__ import annotations

import argparse
import json
import sys
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
from urllib.parse import parse_qs

from rdkit import Chem, RDLogger
from rdkit.Chem.Draw import rdMolDraw2D

from claims import CLAIMS, DISCLAIMER
from search import lookup, lookup_claim, lookup_molecule

RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).parent


def molecule_svg(smiles: str, w: int = 300, h: int = 200) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    d = rdMolDraw2D.MolDraw2DSVG(w, h)
    d.drawOptions().clearBackground = False
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    text = d.GetDrawingText()
    return text[text.index("<svg"):]


PAGE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Markush claim lookup</title>
<style>
 :root {
   --bg:#fbfbf9; --panel:#fff; --ink:#1d2126; --muted:#5d6670; --line:#e3e4e0; --soft:#f2f3ef;
   --in:#a3341f; --in-bg:#fbeae6; --out:#2f6b3d; --out-bg:#e7f2e9; --na:#6c737b; --na-bg:#eef0f1;
   --accent:#2f5a8a; --mol:#fff;
   --mono:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
 }
 @media (prefers-color-scheme:dark){ :root{
   --bg:#15181b; --panel:#1c2024; --ink:#e5e7e9; --muted:#9aa3ab; --line:#2e3439; --soft:#23282d;
   --in:#f0907a; --in-bg:#3a221d; --out:#8fd19e; --out-bg:#1d3223; --na:#9aa3ab; --na-bg:#262b30;
   --accent:#8ab4e6; --mol:#f4f4f1; } }
 *{box-sizing:border-box}
 body{margin:0;background:var(--bg);color:var(--ink);
   font:14px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif}
 main{max-width:860px;margin:0 auto;padding:28px 20px 48px}
 h1{font-size:21px;margin:0 0 4px;letter-spacing:-.01em}
 h2{font-size:13px;text-transform:uppercase;letter-spacing:.06em;color:var(--muted);
   margin:26px 0 8px;font-weight:600}
 p{margin:6px 0}
 .lede{color:var(--muted)}
 .warn{margin:12px 0;padding:9px 12px;border-left:3px solid var(--accent);background:var(--soft);
   border-radius:0 6px 6px 0;font-size:13px}
 form{margin:18px 0}
 textarea{width:100%;min-height:86px;padding:10px 12px;border:1px solid var(--line);
   border-radius:7px;background:var(--panel);color:var(--ink);font-family:var(--mono);
   font-size:13px;resize:vertical}
 textarea:focus{outline:2px solid var(--accent);outline-offset:-1px}
 .row{display:flex;gap:10px;align-items:center;margin-top:9px;flex-wrap:wrap}
 button{padding:7px 16px;border-radius:6px;border:1px solid var(--accent);background:var(--accent);
   color:#fff;font-size:13px;font-weight:600;cursor:pointer}
 button.ghost{background:transparent;color:var(--accent)}
 label{font-size:13px;color:var(--muted);display:flex;gap:5px;align-items:center}
 .examples{font-size:12.5px;color:var(--muted);margin-top:10px}
 .examples a{color:var(--accent);text-decoration:none;font-family:var(--mono);font-size:12px}
 .examples a:hover{text-decoration:underline}
 .panel{background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:14px 16px;
   margin:12px 0}
 .pill{display:inline-block;padding:1px 8px;border-radius:999px;font-size:11.5px;font-weight:600}
 .in{color:var(--in);background:var(--in-bg)} .out{color:var(--out);background:var(--out-bg)}
 .na{color:var(--na);background:var(--na-bg)}
 .headline{font-size:15px;margin:0 0 4px}
 .mol{background:var(--mol);border-radius:6px;display:inline-block;line-height:0}
 .mol svg{display:block}
 .smi{font-family:var(--mono);font-size:12px;color:var(--muted);word-break:break-all}
 table{border-collapse:collapse;width:100%;margin-top:4px}
 th,td{text-align:left;padding:6px 8px;border-bottom:1px solid var(--line);vertical-align:top;
   font-size:13px}
 th{font-size:12px;color:var(--muted);font-weight:600}
 .num{text-align:right;font-variant-numeric:tabular-nums;font-family:var(--mono)}
 .err{color:var(--in)}
 code{font-family:var(--mono);font-size:12.5px;background:var(--soft);padding:1px 5px;
   border-radius:4px}
 footer{margin-top:34px;padding-top:12px;border-top:1px solid var(--line);color:var(--muted);
   font-size:12.5px}
 .caveat{font-size:12.5px;color:var(--muted);margin:8px 0 2px}
</style></head><body><main>
<h1>Markush claim lookup</h1>
<p class="lede">Enter a molecule as SMILES, or paste the text of a claim.</p>
<div class="warn"><strong>__CLAIMCOUNT__ invented claims in the store.</strong>
 They are not real patents. A compound no stored claim covers has not been cleared — most
 often it just means no claim here covers that chemical family. Search results for counsel,
 not a legal opinion.</div>

<form method="post" action="/">
 <textarea name="q" placeholder="CC(C)c1ccnc(Nc2ccc(F)cc2)n1&#10;&#10;or: A compound of formula I, a quinazoline bearing R1 at the 6-position..."
   autofocus>__QUERY__</textarea>
 <div class="row">
  <button type="submit">Check</button>
  <label><input type="radio" name="kind" value="auto" __AUTO__> detect</label>
  <label><input type="radio" name="kind" value="molecule" __MOL__> molecule</label>
  <label><input type="radio" name="kind" value="claim" __CLM__> claim text</label>
 </div>
 <div class="examples">Try:
  <a href="/?q=C1CC1c1ccnc(Nc2ccc(-c3ccc(F)cc3)cc2)n1">covered compound</a> ·
  <a href="/?q=O1CCN(CC1)c1ccnc(Nc2ccc(N3CCOCC3)cc2)n1">the blind spot</a> ·
  <a href="/?q=CC(C)(C)c1ccnc(Nc2ccc(F)cc2)n1">outside, with a reason</a> ·
  <a href="/?q=CC(%3DO)Oc1ccccc1C(%3DO)O">aspirin (no claim for it)</a>
 </div>
</form>
__RESULT__
<footer>__DISCLAIMER__ Literal scope only: no doctrine of equivalents, no salt, tautomer or
stereochemistry normalization. Design-around candidates are ranked by structural similarity
alone; synthetic accessibility and retained potency are not assessed.</footer>
</main></body></html>
"""


def esc(s) -> str:
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            .replace('"', "&quot;"))


def render_result(result: dict) -> str:
    if result is None:
        return ""
    if not result.get("ok"):
        return f'<div class="panel err">{esc(result.get("error"))}</div>'

    if result.get("kind") == "claim":
        pill = ('<span class="pill out">family in store</span>' if result["in_store"]
                else '<span class="pill na">not in store</span>')
        out = [f'<div class="panel"><p class="headline">{pill}</p>'
               f'<p>{esc(result["message"]).replace(chr(10), "<br>")}</p></div>']
        for h in result.get("matches", []):
            rows = "".join(
                f"<tr><td><b>{esc(p)}</b></td><td>{esc(', '.join(labels))}</td></tr>"
                for p, labels in h["r_groups"].items())
            prov = "".join(f"<tr><td>proviso</td><td>{esc(t)}</td></tr>" for t in h["provisos"])
            out.append(
                f'<div class="panel"><p class="headline">{esc(h["claim_id"])} · '
                f'{esc(h["title"])}</p>'
                f'<p class="smi">{esc(h["core_smarts"])}</p>'
                f'<p class="caveat">{esc(h["status"])}, expires {esc(h["expiry"])}</p>'
                f'<table>{rows}{prov}</table></div>')
        return "\n".join(out)

    inside = result["inside"]
    if inside:
        pill = f'<span class="pill in">inside {esc(", ".join(inside))}</span>'
    elif result["scaffold_known"]:
        pill = '<span class="pill out">outside every stored claim</span>'
    else:
        pill = '<span class="pill na">no claim for this scaffold</span>'

    svg = molecule_svg(result["smiles"])
    def verdict_row(v) -> str:
        if v["inside"]:
            badge = '<span class="pill in">INSIDE</span>'
            why = ", ".join(f"{p} = {lab}" for p, lab in v["assignment"].items())
        elif v["core_matched"]:
            badge = '<span class="pill out">outside</span>'
            why = v["reason"]
        else:
            badge = '<span class="pill na">no core</span>'
            why = v["reason"]
        return (f'<tr><td><b>{esc(v["claim_id"])}</b></td><td>{badge}</td>'
                f'<td>{esc(why)}</td>'
                f'<td class="caveat">{esc(v["status"])}<br>exp. {esc(v["expiry"])}</td></tr>')

    rows = "".join(verdict_row(v) for v in result["verdicts"])

    out = [f'<div class="panel"><p class="headline">{pill}</p>'
           f'<p>{esc(result["message"])}</p>'
           f'<div class="mol">{svg}</div>'
           f'<p class="smi">{esc(result["smiles"])}</p>'
           f'<table><tr><th>Claim</th><th>Verdict</th><th>Why</th><th>Status</th></tr>'
           f'{rows}</table></div>']

    if result["design_around"]:
        da = "".join(
            f'<tr><td>{i}</td><td>{esc(c["transform"])}</td>'
            f'<td class="smi">{esc(c["smiles"])}</td>'
            f'<td class="num">{c["similarity"]:.3f}</td></tr>'
            for i, c in enumerate(result["design_around"], 1))
        out.append(
            '<div class="panel"><p class="headline">Nearest edits clear of every stored claim</p>'
            '<p class="caveat">Synthetic accessibility and retained potency are not assessed. '
            'A candidate clear of every claim may be unmakeable or inactive.</p>'
            f'<table><tr><th>#</th><th>Transform</th><th>SMILES</th>'
            f'<th class="num">Tanimoto</th></tr>{da}</table></div>')
    return "\n".join(out)


def page(query: str = "", kind: str = "auto", result: dict = None) -> bytes:
    html = (PAGE
            .replace("__CLAIMCOUNT__", str(len(CLAIMS)))
            .replace("__QUERY__", esc(query))
            .replace("__AUTO__", "checked" if kind == "auto" else "")
            .replace("__MOL__", "checked" if kind == "molecule" else "")
            .replace("__CLM__", "checked" if kind == "claim" else "")
            .replace("__RESULT__", render_result(result))
            .replace("__DISCLAIMER__", esc(DISCLAIMER)))
    return html.encode("utf-8")


def run_query(query: str, kind: str) -> dict:
    query = query.strip()
    if not query:
        return None
    if kind == "molecule":
        result = lookup_molecule(query); result["kind"] = "molecule"
    elif kind == "claim":
        result = lookup_claim(query); result["kind"] = "claim"
    else:
        result = lookup(query)
    return result


class Handler(BaseHTTPRequestHandler):
    server_version = "MarkushLookup/1.0"

    def _send(self, body: bytes, status: int = 200, ctype: str = "text/html; charset=utf-8"):
        self.send_response(status)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("X-Content-Type-Options", "nosniff")
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        path, _, raw = self.path.partition("?")
        params = parse_qs(raw)
        query = (params.get("q") or [""])[0]
        kind = (params.get("kind") or ["auto"])[0]
        if path == "/api":
            result = run_query(query, kind)
            self._send(json.dumps(result, indent=1).encode(), ctype="application/json")
            return
        if path not in ("/", "/index.html"):
            self._send(b"not found", 404, "text/plain; charset=utf-8")
            return
        self._send(page(query, kind, run_query(query, kind)))

    def do_POST(self):
        length = int(self.headers.get("Content-Length") or 0)
        if length > 100_000:
            self._send(b"query too long", 413, "text/plain; charset=utf-8")
            return
        fields = parse_qs(self.rfile.read(length).decode("utf-8", "replace"))
        query = (fields.get("q") or [""])[0]
        kind = (fields.get("kind") or ["auto"])[0]
        self._send(page(query, kind, run_query(query, kind)))

    def log_message(self, fmt, *args):
        sys.stderr.write("  %s\n" % (fmt % args))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--port", type=int, default=8000)
    args = ap.parse_args(argv)

    server = HTTPServer(("127.0.0.1", args.port), Handler)
    print(f"Markush claim lookup on http://127.0.0.1:{args.port}")
    print(f"{DISCLAIMER}  Ctrl-C to stop.")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nstopped")
    return 0


if __name__ == "__main__":
    sys.exit(main())

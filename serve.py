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
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500&family=IBM+Plex+Sans:wght@400;500;600&family=Newsreader:opsz,wght@6..72,400;6..72,500;6..72,600&display=swap">
<style>
 :root {
   --paper:#f1f4f6; --panel:#fff; --panel-2:#f8fafb;
   --ink:#111b21; --ink-2:#4a565f; --ink-3:#78848d;
   --rule:#dde4e8; --rule-2:#c6d0d6;
   --blue:#1b3a5c; --blue-2:#2f5a8a; --blue-soft:#e8eef4;
   --in:#ac241b; --in-bg:#fbe9e6; --out:#1d6648; --out-bg:#e2f0e9;
   --na:#697681; --na-bg:#eceff1; --amber:#825400; --amber-bg:#fbf0d9;
   --mol:#fff;
   --sans:"IBM Plex Sans",-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;
   --serif:"Newsreader",Iowan Old Style,Georgia,"Times New Roman",serif;
   --mono:"IBM Plex Mono",ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
   --shadow:0 1px 2px rgba(17,27,33,.05),0 8px 24px -16px rgba(17,27,33,.25);
 }
 @media (prefers-color-scheme:dark){ :root{
   --paper:#10171c; --panel:#18212a; --panel-2:#1d2832;
   --ink:#e7edf1; --ink-2:#a9b7c1; --ink-3:#7d8c97;
   --rule:#27333d; --rule-2:#33434f;
   --blue:#8db6e4; --blue-2:#8db6e4; --blue-soft:#1d2b3a;
   --in:#f39880; --in-bg:#3b221c; --out:#83d2a6; --out-bg:#16322a;
   --na:#93a2ad; --na-bg:#222d36; --amber:#e2b776; --amber-bg:#342916;
   --mol:#f3f5f4; --shadow:0 1px 2px rgba(0,0,0,.4),0 8px 24px -16px rgba(0,0,0,.8); } }
 *{box-sizing:border-box}
 body{margin:0;background:var(--paper);color:var(--ink);
   font:400 15px/1.6 var(--sans);-webkit-font-smoothing:antialiased}
 a{color:var(--blue-2);text-underline-offset:2px}
 :focus-visible{outline:2px solid var(--blue-2);outline-offset:2px;border-radius:3px}
 .topbar{display:flex;align-items:center;gap:20px;padding:0 24px;height:56px;
   border-bottom:1px solid var(--rule);background:var(--panel)}
 .mark{font-family:var(--serif);font-size:19px;font-weight:600;letter-spacing:-.01em;
   color:var(--ink);text-decoration:none;white-space:nowrap}
 .topbar nav{margin-left:auto;display:flex;gap:18px}
 .topbar nav a{color:var(--ink-2);font-size:13.5px;text-decoration:none}
 .topbar nav a:hover{color:var(--ink);text-decoration:underline}
 .flag{font-size:12px;color:var(--amber);background:var(--amber-bg);padding:3px 9px;
   border-radius:4px;border:1px solid color-mix(in srgb,var(--amber) 28%,transparent);white-space:nowrap}
 main{max-width:880px;margin:0 auto;padding:40px 24px 64px}
 @media (max-width:620px){ .topbar{flex-wrap:wrap;height:auto;padding:9px 18px;gap:8px}
   .mark{font-size:16.5px;white-space:normal} .flag{font-size:11.5px}
   main{padding:30px 18px 56px} }
 h1{font-family:var(--serif);font-weight:600;font-size:clamp(28px,4vw,38px);line-height:1.1;
   letter-spacing:-.018em;margin:0 0 12px;max-width:18ch}
 h2{font-family:var(--serif);font-weight:600;font-size:20px;margin:28px 0 6px;letter-spacing:-.01em}
 p{margin:0 0 10px}
 .lede{color:var(--ink-2);max-width:62ch}
 .warn{margin:18px 0 22px;padding:12px 15px;background:var(--panel);border:1px solid var(--rule);
   border-left:4px solid var(--amber);border-radius:0 8px 8px 0;font-size:13.5px;color:var(--ink-2)}
 .warn strong{color:var(--ink)}
 form{margin:0 0 8px}
 .field{background:var(--panel);border:1px solid var(--rule);border-radius:10px;
   box-shadow:var(--shadow);padding:6px 6px 10px}
 textarea{width:100%;min-height:104px;padding:13px 14px;border:0;border-radius:8px;
   background:transparent;color:var(--ink);font-family:var(--mono);font-size:13.5px;
   line-height:1.5;resize:vertical}
 textarea:focus{outline:0}
 .field:focus-within{border-color:var(--blue-2);box-shadow:0 0 0 3px var(--blue-soft)}
 .row{display:flex;gap:12px;align-items:center;flex-wrap:wrap;padding:0 8px}
 button{padding:9px 20px;border-radius:7px;border:1px solid var(--blue);background:var(--blue);
   color:#fff;font-family:var(--sans);font-size:14px;font-weight:600;cursor:pointer}
 button:hover{background:var(--blue-2);border-color:var(--blue-2)}
 .seg{display:flex;border:1px solid var(--rule-2);border-radius:7px;overflow:hidden}
 .seg label{position:relative;font-size:13px;color:var(--ink-2);padding:7px 13px;cursor:pointer;
   border-right:1px solid var(--rule-2)}
 .seg label:last-child{border-right:0}
 .seg input{position:absolute;opacity:0;width:0;height:0}
 .seg label:has(input:checked){background:var(--blue-soft);color:var(--blue);font-weight:500}
 .seg label:has(input:focus-visible){outline:2px solid var(--blue-2);outline-offset:-2px}
 .examples{margin-top:14px;display:flex;gap:8px;flex-wrap:wrap;align-items:center}
 .examples b{font-size:13px;color:var(--ink-3);font-weight:400}
 .examples a{font-size:12.5px;color:var(--ink-2);text-decoration:none;background:var(--panel);
   border:1px solid var(--rule);border-radius:999px;padding:4px 11px}
 .examples a:hover{border-color:var(--blue-2);color:var(--blue-2)}
 .panel{background:var(--panel);border:1px solid var(--rule);border-radius:10px;
   box-shadow:var(--shadow);padding:18px 20px;margin:14px 0}
 .pill{display:inline-block;padding:2px 9px;border-radius:4px;font-size:11.5px;font-weight:600}
 .in{color:var(--in);background:var(--in-bg)} .out{color:var(--out);background:var(--out-bg)}
 .na{color:var(--na);background:var(--na-bg)}
 .headline{font-family:var(--serif);font-size:19px;font-weight:600;margin:0 0 8px;
   letter-spacing:-.01em;display:flex;gap:10px;align-items:center;flex-wrap:wrap}
 .mol{background:var(--mol);border:1px solid var(--rule);border-radius:8px;display:inline-block;
   line-height:0;padding:4px;margin:4px 0}
 .mol svg{display:block;max-width:100%;height:auto}
 .smi{font-family:var(--mono);font-size:12px;color:var(--ink-3);word-break:break-all}
 table{border-collapse:collapse;width:100%;margin-top:8px}
 th,td{text-align:left;padding:8px 10px;border-bottom:1px solid var(--rule);vertical-align:top;
   font-size:13.5px}
 tr:last-child td{border-bottom:0}
 th{font-size:12.5px;color:var(--ink-3);font-weight:500}
 .num{text-align:right;font-family:var(--mono);font-variant-numeric:tabular-nums}
 .err{color:var(--in);border-left:4px solid var(--in)}
 code{font-family:var(--mono);font-size:12.5px;background:var(--panel-2);padding:1px 5px;
   border-radius:4px}
 footer{margin-top:48px;padding-top:16px;border-top:1px solid var(--rule);color:var(--ink-3);
   font-size:13px;max-width:80ch}
 .caveat{font-size:12.5px;color:var(--ink-3);margin:6px 0 2px}
</style></head><body>
<header class="topbar">
 <a class="mark" href="/">Markush claim lookup</a>
 <nav><a href="/report">Demo report</a></nav>
 <span class="flag">Invented claims, not real patents</span>
</header>
<main>
<h1>Check a molecule against the claim store</h1>
<p class="lede">Paste a SMILES string and the engine decides whether it falls inside any stored
 claim, naming the position assignment that put it there. Paste claim text instead and it looks
 for the family that claim belongs to.</p>
<div class="warn"><strong>__CLAIMCOUNT__ invented claims in the store.</strong>
 They are not real patents. A compound no stored claim covers has not been cleared — most
 often it just means no claim here covers that chemical family. Search results for counsel,
 not a legal opinion.</div>

<form method="post" action="/">
 <div class="field">
  <textarea name="q" placeholder="CC(C)c1ccnc(Nc2ccc(F)cc2)n1&#10;&#10;or: A compound of formula I, a quinazoline bearing R1 at the 6-position..."
    autofocus>__QUERY__</textarea>
  <div class="row">
   <button type="submit">Check</button>
   <div class="seg">
    <label><input type="radio" name="kind" value="auto" __AUTO__> Detect</label>
    <label><input type="radio" name="kind" value="molecule" __MOL__> Molecule</label>
    <label><input type="radio" name="kind" value="claim" __CLM__> Claim text</label>
   </div>
  </div>
 </div>
 <div class="examples"><b>Try</b>
  <a href="/?q=C1CC1c1ccnc(Nc2ccc(-c3ccc(F)cc3)cc2)n1">a covered compound</a>
  <a href="/?q=O1CCN(CC1)c1ccnc(Nc2ccc(N3CCOCC3)cc2)n1">the blind spot</a>
  <a href="/?q=CC(C)(C)c1ccnc(Nc2ccc(F)cc2)n1">outside, with a reason</a>
  <a href="/?q=CC(%3DO)Oc1ccccc1C(%3DO)O">aspirin, which nothing here claims</a>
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
        if path == "/report":
            # The generated demo report, if export.py and build.py have been run.
            report = Path(__file__).resolve().parent / "index.html"
            try:
                self._send(report.read_bytes())
            except OSError:
                self._send(b"No report yet. Run export.py then build.py to generate index.html.",
                           404, "text/plain; charset=utf-8")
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

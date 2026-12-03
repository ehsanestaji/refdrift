"""Export ready-to-deploy plantgraph.se web lookup page and AI chatbot tool package."""

from __future__ import annotations

import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path
from typing import Any

TOOL_SCHEMA: dict[str, Any] = {
    "name": "lookup_arabidopsis_tair12_transition",
    "description": (
        "Look up exact Arabidopsis thaliana Araport11 (TAIR10) to TAIR12 (Col-CC.v2) "
        "locus transitions, genomic coordinate shifts, biotype reclassifications, "
        "5'-TSS / 3'-TES shifts, protein sequence conservation, and replacement targets "
        "for one or more AGI identifiers (e.g. AT1G29418) or gene symbols (e.g. NAC001)."
    ),
    "parameters": {
        "type": "object",
        "properties": {
            "queries": {
                "type": "array",
                "items": {"type": "string"},
                "description": "AGI locus codes (AT[1-5]Gxxxxx) or Arabidopsis gene symbols.",
            }
        },
        "required": ["queries"],
    },
}

CHATBOT_TOOL_PY = '''"""Drop-in PlantGraph AI chatbot tool for Araport11 <-> TAIR12 locus lookup."""

from __future__ import annotations

import gzip
import json
import re
from pathlib import Path
from typing import Any

_INDEX_CACHE: dict[str, Any] | None = None


def _load_index(index_path: Path | None = None) -> dict[str, Any]:
    global _INDEX_CACHE
    if _INDEX_CACHE is None:
        p = index_path or (Path(__file__).parent / "tair12_agi_lookup_index.json.gz")
        opener = gzip.open if p.name.endswith(".gz") else open
        with opener(p, "rt", encoding="utf-8") as fh:
            _INDEX_CACHE = json.load(fh)
    return _INDEX_CACHE


def lookup_arabidopsis_tair12_transition(
    queries: list[str],
    index_path: Path | None = None,
) -> dict[str, Any]:
    """Resolve AGI codes or gene symbols against the 42,660-locus Araport11-to-TAIR12 map."""
    idx = _load_index(index_path)
    loci = idx["loci"]
    symbols = idx["symbols"]
    results: list[dict[str, Any]] = []
    for raw in queries[:200]:
        q = re.sub(r"\\.\\d+$", "", raw.strip()).upper()
        if not q:
            continue
        if q in loci:
            results.append({"query": raw, "matched_agi": q, **loci[q]})
        elif q in symbols:
            for agi in symbols[q]:
                results.append({"query": raw, "matched_agi": agi, **loci[agi]})
        else:
            results.append({
                "query": raw,
                "matched_agi": None,
                "status": "not_in_araport11_or_tair12",
                "note": (
                    "Identifier is absent from Araport11 and TAIR12 nuclear catalogs "
                    "(check pre-Araport11 TAIR10 retirees or organellar AT[CM]G loci)."
                ),
            })
    return {"count": len(results), "results": results}
'''

INDEX_HTML = "\n".join(
    [
        "<!DOCTYPE html>",
        '<html lang="en">',
        "<head>",
        '<meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width, initial-scale=1">',
        "<title>Arabidopsis Araport11 <-> TAIR12 Lookup | PlantGraph</title>",
        "<style>",
        "  :root { --bg:#f8fafc; --card:#fff; --ink:#0f172a; --muted:#475569;",
        "          --accent:#1f4e79; --border:#e2e8f0; }",
        "  body { font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;",
        "         background:var(--bg); color:var(--ink); margin:0; padding:2rem 1rem; }",
        "  .wrap { max-width:1120px; margin:0 auto; }",
        "  h1 { font-size:1.5rem; margin:0 0 0.35rem; color:var(--accent); }",
        "  p.sub { margin:0 0 1.25rem; color:var(--muted); font-size:0.95rem; }",
        "  .panel { background:var(--card); border:1px solid var(--border);",
        "           border-radius:10px; padding:1.1rem; margin-bottom:1.25rem; }",
        "  textarea { width:100%; box-sizing:border-box; min-height:84px; padding:0.65rem;",
        "             border:1px solid #cbd5e1; border-radius:6px; font-family:monospace; }",
        "  .bar { display:flex; gap:0.6rem; align-items:center; flex-wrap:wrap;",
        "         margin-top:0.65rem; }",
        "  button { background:var(--accent); color:#fff; border:none; border-radius:6px;",
        "           padding:0.5rem 1rem; font-size:0.9rem; cursor:pointer; font-weight:600; }",
        "  button.sec { background:#e2e8f0; color:var(--ink); }",
        "  .stats { font-size:0.88rem; color:var(--muted); margin-left:auto; }",
        "  table { width:100%; border-collapse:collapse; font-size:0.84rem; background:#fff; }",
        "  th, td { border-bottom:1px solid var(--border); padding:0.5rem; text-align:left; }",
        "  th { background:#f1f5f9; font-weight:600; position:sticky; top:0; }",
        "  .badge { display:inline-block; padding:0.12rem 0.45rem; border-radius:999px;",
        "           font-size:0.76rem; font-weight:600; }",
        "  .b-unchanged { background:#dcfce7; color:#166534; }",
        "  .b-model_changed { background:#dbeafe; color:#1e40af; }",
        "  .b-retired, .b-reassigned, .b-merged { background:#fee2e2; color:#991b1b; }",
        "  .b-new_in_tair12 { background:#fef3c7; color:#92400e; }",
        "</style>",
        "</head>",
        "<body>",
        '<div class="wrap">',
        "  <h1>Arabidopsis Araport11 (TAIR10) &leftrightarrow; TAIR12 (Col-CC.v2) Lookup</h1>",
        '  <p class="sub">Search all 42,660 nuclear AGI loci by AGI code or gene symbol.</p>',
        '  <div class="panel">',
        '    <textarea id="q" placeholder="Paste AGI IDs or symbols"></textarea>',
        '    <div class="bar">',
        '      <button id="btnSearch">Search Loci</button>',
        '      <button class="sec" id="btnSample">Load Examples</button>',
        '      <button class="sec" id="btnCsv">Export TSV</button>',
        '      <span class="stats" id="statusTxt">Loading 42,660-locus index...</span>',
        "    </div>",
        "  </div>",
        '  <div class="panel" style="overflow-x:auto; padding:0;">',
        '    <table id="tbl">',
        "      <thead><tr>",
        "        <th>Query / AGI</th><th>Symbol</th><th>Transition Status</th>",
        "        <th>Biotype (Araport11 &rarr; TAIR12)</th><th>TAIR10</th><th>Col-CC.v2</th>",
        "        <th>TSS / TES Shift</th><th>Protein / Target &amp; Guidance</th>",
        "      </tr></thead>",
        '      <tbody id="tbody"></tbody>',
        "    </table>",
        "  </div>",
        "</div>",
        "<script>",
        "let DB = null, LAST = [];",
        "fetch('./tair12_agi_lookup_index.json').then(r => r.json()).then(d => {",
        "  DB = d; document.getElementById('statusTxt').textContent = 'Ready (42,660 loci)';",
        "});",
        "function runSearch() {",
        "  if (!DB) return;",
        "  const raw = document.getElementById('q').value.trim();",
        "  const tokens = raw ? raw.split(/[\\s,;]+/).filter(Boolean) : [];",
        "  const rows = [];",
        "  for (const tok of tokens.slice(0, 5000)) {",
        "    const c = tok.replace(/\\.\\d+$/, '').toUpperCase();",
        "    if (DB.loci[c]) rows.push([c, DB.loci[c]]);",
        "    else if (DB.symbols[c]) for (const a of DB.symbols[c]) rows.push([a, DB.loci[a]]);",
        "    else rows.push([tok, {s:'',st:'not_found',sub:'',b11:'-',b12:'-',c11:'-',c12:'-',",
        "      dtss:'',dtes:'',p:'',tgt:'',act:'Absent from Araport11 & TAIR12'}]);",
        "  }",
        "  LAST = rows;",
        "  document.getElementById('tbody').innerHTML = rows.map(([agi, r]) => `<tr>",
        "    <td><code>${agi}</code></td><td>${r.s || '-'}</td>",
        "    <td><span class='badge b-${r.st}'>${r.st}${r.sub ? ' ('+r.sub+')' : ''}</span></td>",
        "    <td>${r.b11 || '-'} &rarr; ${r.b12 || '-'}</td>",
        "    <td><code>${r.c11 || '-'}</code></td><td><code>${r.c12 || '-'}</code></td>",
        "    <td>${r.dtss !== '' ? r.dtss+' / '+r.dtes+' bp' : '-'}</td>",
        "    <td>${r.p && r.p !== 'not_protein_coding' ? '<b>'+r.p+'</b>; ' : ''}",
        "        ${r.tgt ? '<code>'+r.tgt+'</code> — ' : ''}${r.act}</td></tr>`).join('');",
        "  document.getElementById('statusTxt').textContent = `Matched ${rows.length} record(s)`;",
        "}",
        "document.getElementById('btnSearch').onclick = runSearch;",
        "document.getElementById('btnSample').onclick = () => {",
        "  document.getElementById('q').value =",
        "    'AT1G29418 AT1G06243 AT1G06247 AT1G43650 AT1G51670 AT1G29179 AT1G3408';",
        "  runSearch();",
        "};",
        "document.getElementById('btnCsv').onclick = () => {",
        "  if (!LAST.length) return;",
        "  const hdr = ['agi','symbol','status','subtype','b11','b12',",
        "    'tair10','colcc','tss_shift','tes_shift','protein','targets','action'];",
        "  const lines = [hdr.join('\\t'), ...LAST.map(([a,r]) => [a,r.s,r.st,r.sub,",
        "    r.b11,r.b12,r.c11,r.c12,r.dtss,r.dtes,r.p,r.tgt,r.act].join('\\t'))];",
        "  const blob = new Blob([lines.join('\\n')], {type:'text/tab-separated-values'});",
        "  const el = document.createElement('a'); el.href = URL.createObjectURL(blob);",
        "  el.download = 'tair12_lookup_results.tsv'; el.click();",
        "};",
        "</script>",
        "</body>",
        "</html>",
    ]
)


def export_plantgraph_module(s1_tsv: Path, out_dir: Path) -> dict[str, Any]:
    """Build static web lookup bundle + AI chatbot tool package for plantgraph.se."""
    out_dir.mkdir(parents=True, exist_ok=True)
    loci: dict[str, dict[str, Any]] = {}
    symbols: dict[str, list[str]] = defaultdict(list)

    with s1_tsv.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            agi = r["agi_id"]
            sym = r["gene_symbol"].strip()
            c11 = (
                f"{r['araport11_chr']}:{r['araport11_start']}-{r['araport11_end']}"
                f"({r['araport11_strand']})"
                if r["araport11_chr"]
                else ""
            )
            c12 = (
                f"{r['tair12_colcc_chr']}:{r['tair12_colcc_start']}-{r['tair12_colcc_end']}"
                f"({r['tair12_strand']})"
                if r["tair12_colcc_chr"]
                else ""
            )
            loci[agi] = {
                "s": sym,
                "st": r["transition_class"],
                "sub": r["model_change_subtype"],
                "b11": r["araport11_biotype"],
                "b12": r["tair12_biotype"],
                "c11": c11,
                "c12": c12,
                "dtss": r["lifted_tss_shift_bp"],
                "dtes": r["lifted_tes_shift_bp"],
                "p": r["protein_conservation"],
                "tgt": r["replacement_or_colcc_overlap"],
                "act": r["recommended_action"],
            }
            if sym:
                symbols[sym.upper()].append(agi)

    payload = {
        "version": "TAIR12_GCA_978657495.1",
        "total_loci": len(loci),
        "loci": loci,
        "symbols": dict(symbols),
    }
    json_str = json.dumps(payload, separators=(",", ":"), sort_keys=True)
    (out_dir / "tair12_agi_lookup_index.json").write_text(json_str, encoding="utf-8")
    with gzip.open(out_dir / "tair12_agi_lookup_index.json.gz", "wt", encoding="utf-8") as gz:
        gz.write(json_str)

    (out_dir / "index.html").write_text(INDEX_HTML + "\n", encoding="utf-8")
    (out_dir / "plantgraph_chatbot_tool.py").write_text(CHATBOT_TOOL_PY, encoding="utf-8")
    (out_dir / "tool_schema.json").write_text(
        json.dumps(TOOL_SCHEMA, indent=2) + "\n", encoding="utf-8"
    )
    (out_dir / "README_DEPLOY.md").write_text(
        "# PlantGraph.se Araport11 <-> TAIR12 Web & Chatbot Module\n\n"
        "1. **Web Page (`https://plantgraph.se/tair12`):** Host `index.html` and "
        "`tair12_agi_lookup_index.json` in the same static directory.\n"
        "2. **PlantGraph AI Chatbot Integration:** Register `tool_schema.json` in LLM "
        "tools and route calls to `lookup_arabidopsis_tair12_transition(queries)` in "
        "`plantgraph_chatbot_tool.py`.\n",
        encoding="utf-8",
    )
    return {"total_loci": len(loci), "indexed_symbols": len(symbols)}

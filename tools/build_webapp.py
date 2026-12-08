#!/usr/bin/env python3
"""Build the zero-backend Pyodide WASM browser studio (Mode A) + standalone HTML samples (Mode B) for prottopo."""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))


def build(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    pkg_files = {p.name: p.read_text(encoding="utf-8") for p in sorted((REPO / "prottopo").glob("*.py"))}
    spec_txt = (REPO / "examples/demo/rossmann_spec.json").read_text(encoding="utf-8")
    pdb_txt = (REPO / "examples/demo/rossmann_core.pdb").read_text(encoding="utf-8")
    fasta_txt = (REPO / "examples/demo/mdh_family.fasta").read_text(encoding="utf-8")
    topo_svg = (REPO / "examples/rossmann_topology.svg").read_text(encoding="utf-8")
    msa_svg = (REPO / "examples/demo/mdh_msa_demo.svg").read_text(encoding="utf-8")

    for fn in ("rossmann_report.html", "mdh_msa_report.html"):
        src = REPO / "examples/demo" / fn
        if src.is_file():
            shutil.copy2(src, out_dir / fn)

    vfs_json = json.dumps(pkg_files).replace("</", r"<\/")
    init_json = json.dumps({"topo_svg": topo_svg, "msa_svg": msa_svg}).replace("</", r"<\/")

    html = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>prottopo — Zero-Install Browser Protein Topology &amp; MSA Studio</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f1f5f9;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:20px}}
  .wrap{{max-width:1160px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:18px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:16px}}
  .hdr h1{{font-size:18px;font-weight:700}}
  .sub{{font-size:12.5px;color:#94a3b8;margin-top:4px}}
  .pill{{font-size:11.5px;padding:4px 10px;border-radius:999px;background:#1e293b;border:1px solid #334155;color:#38bdf8;font-family:monospace}}
  .pill.ready{{color:#4ade80;border-color:#166534;background:rgba(22,101,52,0.25)}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:7px 13px;border-radius:7px;font-size:12.5px;cursor:pointer;font-weight:600;text-decoration:none}}
  .btn.pri{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .tabs{{display:flex;gap:8px;margin-bottom:14px}}
  .tab{{padding:9px 16px;border-radius:9px;background:#e2e8f0;color:#334155;font-weight:700;font-size:13.5px;cursor:pointer;border:none}}
  .tab.act{{background:#0f172a;color:#fff}}
  .panel{{background:#fff;border:1px solid #cbd5e1;border-radius:12px;padding:18px;margin-bottom:16px}}
  .split{{display:grid;grid-template-columns:360px 1fr;gap:16px}}
  @media(max-width:900px){{.split{{grid-template-columns:1fr}}}}
  textarea{{width:100%;height:270px;padding:10px;border:1px solid #cbd5e1;border-radius:8px;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12px;margin-bottom:8px}}
  .svg-stage{{border:1px solid #e2e8f0;border-radius:10px;padding:14px;background:#fff;overflow:auto;text-align:center}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="prottopo — Browser Topology &amp; ESPript MSA Studio (Mode A: WASM · Mode B: Offline HTML)" data-ja="prottopo — 二次構造トポロジー＆MSA描画スタジオ（モードA: WASM · モードB: 単一HTML出力）">prottopo — Browser Topology &amp; ESPript MSA Studio (Mode A: WASM · Mode B: Offline HTML)</h1>
      <div class="sub" data-en="Dijkstra orthogonal connector routing &amp; subsequence-matched MSA secondary-structure tracks (100% client-side)." data-ja="ダイクストラ直交コネクタ配線＆欠損ループ対応MSA二次構造トラック描画（完全ブラウザ内実行）。">Dijkstra orthogonal connector routing &amp; subsequence-matched MSA secondary-structure tracks (100% client-side).</div>
    </div>
    <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap">
      <span class="pill" id="wasm-pill" data-en="⚡ Instant Demo Active (Loading WASM...)" data-ja="⚡ 即時デモ表示中（WASM読込中...）">⚡ Instant Demo Active (Loading WASM...)</span>
      <button class="btn pri" onclick="exportHtml()" data-en="⬇ Export Offline HTML (Mode B)" data-ja="⬇ 単一HTMLレポート保存（モードB）">⬇ Export Offline HTML (Mode B)</button>
      <a class="btn" href="https://github.com/polyketide/prottopo" target="_blank" rel="noopener">GitHub</a>
      <button class="btn act" id="b-en" onclick="setLang('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setLang('ja')">日本語</button>
    </div>
  </div>

  <div class="tabs">
    <button class="tab act" id="t-topo" onclick="sw('topo')" data-en="1. Declarative Topology Diagram (JSON Spec / PDB HELIX+SHEET)" data-ja="1. 宣言的トポロジー図（JSONグリッド仕様 / PDB抽出）">1. Declarative Topology Diagram (JSON Spec / PDB HELIX+SHEET)</button>
    <button class="tab" id="t-msa" onclick="sw('msa')" data-en="2. ESPript-Style Annotated MSA + PDB SS Track" data-ja="2. ESPript風マルチプルアライメント＋二次構造トラック">2. ESPript-Style Annotated MSA + PDB SS Track</button>
  </div>

  <div id="p-topo" class="panel">
    <div class="split">
      <div>
        <div style="font-size:12.5px;font-weight:700;margin-bottom:6px" data-en="Declarative Layout Spec JSON (edit row/col live):" data-ja="宣言的レイアウト JSON（row/col を編集して再描画）:">Declarative Layout Spec JSON (edit row/col live):</div>
        <textarea id="spec-in">{spec_txt}</textarea>
        <div style="display:flex;gap:8px;flex-wrap:wrap">
          <button class="btn pri" onclick="runTopo()" data-en="▶ Render Orthogonal SVG" data-ja="▶ 直交配線SVGを再描画">▶ Render Orthogonal SVG</button>
          <button class="btn" onclick="dlSvg('topo')" data-en="⬇ Download SVG" data-ja="⬇ SVG保存">⬇ Download SVG</button>
        </div>
      </div>
      <div class="svg-stage" id="topo-stage"></div>
    </div>
  </div>

  <div id="p-msa" class="panel" style="display:none">
    <div class="split">
      <div>
        <div style="font-size:12.5px;font-weight:700;margin-bottom:4px" data-en="Aligned FASTA:" data-ja="アライメント済 FASTA:">Aligned FASTA:</div>
        <textarea id="fasta-in" style="height:130px">{fasta_txt}</textarea>
        <div style="font-size:12.5px;font-weight:700;margin-bottom:4px" data-en="Reference PDB (HELIX/SHEET + CA, disordered loop tolerated):" data-ja="参照 PDB（HELIX/SHEET＋CA座標、欠損ループ許容）:">Reference PDB (HELIX/SHEET + CA, disordered loop tolerated):</div>
        <textarea id="pdb-in" style="height:130px">{pdb_txt}</textarea>
        <button class="btn pri" onclick="runMsa()" data-en="▶ Render ESPript MSA SVG" data-ja="▶ ESPript風MSAを描画">▶ Render ESPript MSA SVG</button>
      </div>
      <div class="svg-stage" id="msa-stage"></div>
    </div>
  </div>
</div>

<script>
const VFS = {vfs_json};
let STATE = {init_json};
let TAB = 'topo', LANG = 'en', pyReady = null;

function setLang(l){{
  LANG = l;
  document.getElementById('b-en').classList.toggle('act', l==='en');
  document.getElementById('b-ja').classList.toggle('act', l==='ja');
  document.querySelectorAll('[data-en]').forEach(el=>{{ el.textContent = el.getAttribute('data-'+l); }});
}}
function sw(t){{
  TAB = t;
  document.getElementById('t-topo').classList.toggle('act', t==='topo');
  document.getElementById('t-msa').classList.toggle('act', t==='msa');
  document.getElementById('p-topo').style.display = t==='topo'?'block':'none';
  document.getElementById('p-msa').style.display = t==='msa'?'block':'none';
}}
function render(){{
  document.getElementById('topo-stage').innerHTML = STATE.topo_svg;
  document.getElementById('msa-stage').innerHTML = STATE.msa_svg;
}}
function dlSvg(kind){{
  const svg = kind==='topo'?STATE.topo_svg:STATE.msa_svg;
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([svg], {{type:'image/svg+xml'}}));
  a.download = 'prottopo_'+kind+'.svg'; a.click();
}}
async function ensurePy(){{
  if(pyReady) return pyReady;
  pyReady = (async()=>{{
    const s = document.createElement('script');
    s.src = 'https://cdn.jsdelivr.net/pyodide/v0.26.4/full/pyodide.js';
    document.head.appendChild(s);
    await new Promise((r,j)=>{{ s.onload=r; s.onerror=j; }});
    const py = await loadPyodide();
    py.FS.mkdirTree('/app/prottopo');
    for(const [k,v] of Object.entries(VFS)) py.FS.writeFile('/app/prottopo/'+k, v);
    await py.runPythonAsync("import sys; sys.path.insert(0,'/app'); import prottopo");
    const pill = document.getElementById('wasm-pill');
    pill.classList.add('ready');
    pill.setAttribute('data-en','🟢 Local Python 3.12 WASM Ready (0 bytes uploaded)');
    pill.setAttribute('data-ja','🟢 ローカル Python WASM 稼働中（外部送信ゼロ）');
    pill.textContent = pill.getAttribute('data-'+LANG);
    return py;
  }})();
  return pyReady;
}}
async function runTopo(){{
  const py = await ensurePy();
  py.globals.set('_spec_str', document.getElementById('spec-in').value);
  const svg = await py.runPythonAsync(`
import json
from pathlib import Path
from prottopo import topology_figure
sp = json.loads(_spec_str)
res = topology_figure(sp, out_svg="/tmp/out.svg")
Path("/tmp/out.svg").read_text(encoding="utf-8") if res.get("ok") else "<pre>"+json.dumps(res,indent=2)+"</pre>"
`);
  STATE.topo_svg = svg;
  render();
}}
async function runMsa(){{
  const py = await ensurePy();
  py.globals.set('_fa_str', document.getElementById('fasta-in').value);
  py.globals.set('_pdb_str', document.getElementById('pdb-in').value);
  const svg = await py.runPythonAsync(`
import json
from pathlib import Path
from prottopo import msa_ss_figure
Path("/tmp/in.fa").write_text(_fa_str, encoding="utf-8")
Path("/tmp/in.pdb").write_text(_pdb_str, encoding="utf-8")
res = msa_ss_figure("/tmp/in.fa", "/tmp/msa.svg", pdb_path="/tmp/in.pdb", ref_chain="A", legend=True)
Path("/tmp/msa.svg").read_text(encoding="utf-8") if res.get("ok") else "<pre>"+json.dumps(res,indent=2)+"</pre>"
`);
  STATE.msa_svg = svg;
  render();
}}
async function exportHtml(){{
  const py = await ensurePy();
  const svg = TAB==='topo'?STATE.topo_svg:STATE.msa_svg;
  const title = TAB==='topo'?'Declarative Protein Topology Report':'ESPript-Style Annotated MSA Report';
  py.globals.set('_svg_s', svg);
  py.globals.set('_tit_s', title);
  const htmlStr = await py.runPythonAsync("from prottopo.html_report import render_svg_report_html; render_svg_report_html(_tit_s, _svg_s, {{'mode': 'exported_from_wasm_studio'}})");
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([htmlStr], {{type:'text/html'}}));
  a.download = 'prottopo_'+TAB+'_report.html'; a.click();
}}
render();
setTimeout(()=>{{ ensurePy().catch(()=>{{}}); }}, 150);
</script>
</body>
</html>"""
    (out_dir / "index.html").write_text(html, encoding="utf-8")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path("./site"))
    args = ap.parse_args()
    build(args.out)
    print(f"Built prottopo webapp at {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

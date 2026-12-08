"""Zero-CDN offline interactive HTML report (Mode B, EN / 日本語 switchable) for prottopo."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any


def render_svg_report_html(title: str, svg_text: str, meta: dict[str, Any]) -> str:
    """Wrap a topology or ESPript MSA SVG and its audit metadata in a standalone pan/zoom HTML report."""
    meta_json = json.dumps(meta, indent=2, ensure_ascii=False).replace("</", r"<\/")
    t_esc = title.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>prottopo — {t_esc}</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f8fafc;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:24px}}
  .wrap{{max-width:1120px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:16px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:16px}}
  .hdr h1{{font-size:17px;font-weight:700}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:6px 12px;border-radius:7px;font-size:12px;cursor:pointer;text-decoration:none;font-weight:600}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .panel{{background:#fff;border:1px solid #e2e8f0;border-radius:10px;padding:18px;margin-bottom:16px}}
  .canvas-box{{overflow:auto;border:1px solid #cbd5e1;border-radius:8px;padding:16px;background:#fff;text-align:center}}
  pre{{background:#0f172a;color:#e2e8f0;padding:14px;border-radius:8px;overflow-x:auto;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12px}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="prottopo — {t_esc}" data-ja="prottopo — タンパク質二次構造トポロジー＆配列アライメント図">{t_esc}</h1>
      <div style="font-size:12px;color:#94a3b8;margin-top:3px" data-en="100% Standalone HTML (Editable Live-Text SVG · Zero Network)" data-ja="完全スタンドアロンHTML（編集可能ベクターSVG・通信ゼロ）">100% Standalone HTML (Editable Live-Text SVG · Zero Network)</div>
    </div>
    <div style="display:flex;gap:8px;align-items:center">
      <a class="btn" href="https://polyketide.github.io/prottopo/" target="_blank" rel="noopener" data-en="🌐 Open Live Studio" data-ja="🌐 ブラウザ版を開く">🌐 Open Live Studio</a>
      <button class="btn" onclick="dlSvg()">⬇ SVG</button>
      <button class="btn act" id="b-en" onclick="setL('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setL('ja')">日本語</button>
    </div>
  </div>
  <div class="panel">
    <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:10px">
      <span style="font-weight:700" data-en="Interactive Vector Figure" data-ja="インタラクティブ・ベクター図">Interactive Vector Figure</span>
      <label style="font-size:12.5px"><span data-en="Zoom:" data-ja="拡大率:">Zoom:</span> <input type="range" min="0.6" max="2.2" step="0.1" value="1.0" oninput="document.getElementById('svg-inner').style.transform='scale('+this.value+')'"></label>
    </div>
    <div class="canvas-box"><div id="svg-inner" style="transform-origin:top center;display:inline-block">{svg_text}</div></div>
  </div>
  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Routing &amp; Subsequence Coverage Metadata" data-ja="直交ルーティングおよび二次構造マッピング監査メタデータ">Routing &amp; Subsequence Coverage Metadata</div>
    <pre>{meta_json}</pre>
  </div>
</div>
<script>
function setL(l){{
  document.getElementById('b-en').classList.toggle('act', l==='en');
  document.getElementById('b-ja').classList.toggle('act', l==='ja');
  document.querySelectorAll('[data-en]').forEach(el=>{{ el.textContent = el.getAttribute('data-'+l); }});
}}
function dlSvg(){{
  const svg = document.getElementById('svg-inner').innerHTML;
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([svg], {{type:'image/svg+xml'}}));
  a.download = 'prottopo_figure.svg'; a.click();
}}
</script>
</body>
</html>"""

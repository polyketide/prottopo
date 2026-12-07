"""Protein secondary-structure extraction and fast 2D fold schematics.

Reads fixed-width PDB ``HELIX`` and ``SHEET`` records (never ``str.split()``, which desynchronizes
on short or abutting columns) to recover helices, sheet spatial strand ordering, and parallel/
antiparallel strand sense. Refuses to fabricate a fold when ``HELIX``/``SHEET`` records are absent.
"""
from __future__ import annotations

import os


def parse_ss(pdb_path: str, chain: str | None = None) -> dict:
    """Read HELIX + SHEET records -> helices + sheets (with per-strand spatial order + sense)."""
    if not os.path.isfile(pdb_path):
        return {"ok": False, "error": f"no such file: {pdb_path}", "note": "flag"}
    helices, sheets = [], {}
    try:
        with open(pdb_path, encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                rec = ln[:6]
                if rec == "HELIX ":
                    ch = ln[19:20].strip()
                    if chain and ch != chain:
                        continue
                    try:
                        s = int(ln[21:25])
                        e = int(ln[33:37])
                    except ValueError:
                        continue
                    helices.append({"id": ln[11:14].strip(), "chain": ch, "start": s, "end": e})
                elif rec == "SHEET ":
                    ch = ln[21:22].strip()
                    if chain and ch != chain:
                        continue
                    sid = ln[11:14].strip()
                    try:
                        s = int(ln[22:26])
                        e = int(ln[33:37])
                    except ValueError:
                        continue
                    sense_raw = ln[38:40].strip()
                    sense = int(sense_raw) if sense_raw.lstrip("-").isdigit() else 0
                    try:
                        num = int(ln[7:10])
                    except ValueError:
                        num = len(sheets.get(sid, [])) + 1
                    sheets.setdefault(sid, []).append(
                        {"order": num, "chain": ch, "start": s, "end": e, "sense": sense}
                    )
    except OSError as ex:
        return {"ok": False, "error": f"read failed: {ex}", "note": "flag"}
    for sid in sheets:
        sheets[sid].sort(key=lambda x: x["order"])
    if not helices and not sheets:
        return {
            "ok": False,
            "error": (
                "no HELIX/SHEET records in the file — cannot draw a topology from a bare coordinate "
                "model (run DSSP/STRIDE to add them, or use a crystal PDB). flag-not-fabricate."
            ),
            "note": "flag",
        }
    return {
        "ok": True,
        "helices": helices,
        "sheets": sheets,
        "n_helix": len(helices),
        "n_strand": sum(len(v) for v in sheets.values()),
    }


_CHAIN = "#888"
_SHEET_COLORS = ["#8b9bd9", "#e6c84a", "#7db37d", "#cf8fbf", "#e0956b", "#6fc3c3"]
_HELIX_NEUTRAL = "#d7d7e6"


def _elem_label(kind: str, idx: int) -> str:
    return f"β{idx}" if kind == "strand" else f"α{idx}"


def topology_svg(ss: dict, *, title: str = "", key_residues: list | None = None) -> str:
    """Render a fast linear sheet-ordered schematic SVG directly from ``parse_ss`` output."""
    W_STRAND, WGAP, SGAP, X0 = 34, 8, 42, 60
    Y_TOP, Y_BOT = 250, 372
    Y_HELIX, HRW, HRH = 128, 24, 48
    elems, x = [], X0
    sheet_color = {}
    for si, (sid, strands) in enumerate(ss["sheets"].items()):
        sheet_color[sid] = _SHEET_COLORS[si % len(_SHEET_COLORS)]
        cum_up = True
        for j, st in enumerate(strands):
            if j > 0 and st["sense"] == -1:
                cum_up = not cum_up
            elems.append({
                "kind": "strand", "start": st["start"], "end": st["end"],
                "x": x, "up": cum_up, "sheet": sid, "fill": sheet_color[sid],
            })
            x += W_STRAND + WGAP
        x += SGAP
    sheet_width = x
    helices = sorted(ss["helices"], key=lambda h: h["start"])
    for k, h in enumerate(helices):
        hx = X0 + (k + 0.5) * (sheet_width - X0) / max(1, len(helices))
        elems.append({"kind": "helix", "start": h["start"], "end": h["end"], "x": hx})
    elems.sort(key=lambda z: z["start"])
    ci = {"strand": 0, "helix": 0}
    for z in elems:
        ci[z["kind"]] += 1
        z["label"] = _elem_label(z["kind"], ci[z["kind"]])
        if z["kind"] == "strand":
            z["cx"] = z["x"] + W_STRAND / 2
            z["n"] = (z["cx"], Y_BOT if z["up"] else Y_TOP)
            z["c"] = (z["cx"], Y_TOP if z["up"] else Y_BOT)
        else:
            z["cx"] = z["x"]
            z["n"] = z["c"] = (z["cx"], Y_HELIX + HRH / 2)
    Wd, H = max(360, int(sheet_width + 30)), 460
    P = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {Wd} {H}" font-family="Helvetica,Arial,sans-serif">',
        f'<rect x="0" y="0" width="{Wd}" height="{H}" fill="white"/>',
    ]
    if title:
        P.append(f'<text x="{Wd/2}" y="26" text-anchor="middle" font-size="17" font-weight="bold">{title}</text>')
    for a, b in zip(elems, elems[1:]):
        P.append(
            f'<line x1="{a["c"][0]:.0f}" y1="{a["c"][1]:.0f}" x2="{b["n"][0]:.0f}" y2="{b["n"][1]:.0f}" '
            f'stroke="{_CHAIN}" stroke-width="1.6" stroke-linecap="round"/>'
        )
    aw = 10
    for z in elems:
        if z["kind"] == "strand":
            xl, xr, xc = z["x"], z["x"] + W_STRAND, z["cx"]
            if z["up"]:
                yb, yt, yh = Y_BOT, Y_TOP + 20, Y_TOP
                body = f"M{xl},{yb} L{xl},{yt} L{xl-aw+2},{yt} L{xc},{yh} L{xr+aw-2},{yt} L{xr},{yt} L{xr},{yb} Z"
            else:
                yt, yb, yh = Y_TOP, Y_BOT - 20, Y_BOT
                body = f"M{xl},{yt} L{xl},{yb} L{xl-aw+2},{yb} L{xc},{yh} L{xr+aw-2},{yb} L{xr},{yb} L{xr},{yt} Z"
            P.append(f'<path d="{body}" fill="{z["fill"]}" stroke="#33415c" stroke-width="1.4"/>')
            P.append(
                f'<text x="{xc:.0f}" y="{(Y_TOP+Y_BOT)/2+5:.0f}" text-anchor="middle" font-size="13" '
                f'font-weight="bold" fill="#1a1a2a">{z["label"]}</text>'
            )
        else:
            P.append(
                f'<rect x="{z["x"]-HRW/2:.0f}" y="{Y_HELIX-HRH/2:.0f}" width="{HRW}" height="{HRH}" rx="12" '
                f'fill="{_HELIX_NEUTRAL}" stroke="#5a5a72" stroke-width="1.4"/>'
            )
            P.append(
                f'<text x="{z["x"]:.0f}" y="{Y_HELIX+4:.0f}" text-anchor="middle" font-size="12" '
                f'font-weight="bold" fill="#333">{z["label"]}</text>'
            )
    for kr in key_residues or []:
        try:
            ri = int(kr.get("resi"))
        except (TypeError, ValueError):
            continue
        host = next(
            (z for z in elems if z["start"] <= ri <= z["end"]),
            min(elems, key=lambda z: min(abs(ri - z["start"]), abs(ri - z["end"]))) if elems else None,
        )
        if not host:
            continue
        if host["kind"] == "strand":
            mx, my = host["cx"], Y_TOP - 14
        else:
            mx, my = host["cx"] + HRW / 2 + 12, Y_HELIX
        col = kr.get("color") or "#e46a9a"
        lab = str(kr.get("label", ""))[:4]
        P.append(f'<circle cx="{mx:.0f}" cy="{my:.0f}" r="10" fill="white" stroke="{col}" stroke-width="2.5"/>')
        P.append(
            f'<text x="{mx:.0f}" y="{my+4:.0f}" text-anchor="middle" font-size="10.5" font-weight="bold" '
            f'fill="{col}">{lab}</text>'
        )
    if elems:
        for z, lab, col in ((elems[0], "N", "#2a7"), (elems[-1], "C", "#c33")):
            ly = Y_BOT + 28
            P.append(
                f'<line x1="{z["cx"]:.0f}" y1="{Y_BOT:.0f}" x2="{z["cx"]:.0f}" y2="{ly-8:.0f}" '
                f'stroke="{_CHAIN}" stroke-width="1.4"/>'
            )
            P.append(f'<circle cx="{z["cx"]:.0f}" cy="{ly:.0f}" r="10" fill="{col}"/>')
            P.append(
                f'<text x="{z["cx"]:.0f}" y="{ly+5:.0f}" text-anchor="middle" font-size="13" '
                f'font-weight="bold" fill="white">{lab}</text>'
            )
    P.append("</svg>")
    return "\n".join(P)


def topology_diagram(
    pdb_path: str,
    *,
    out_svg: str | None = None,
    chain: str | None = None,
    title: str = "",
    key_residues: list | None = None,
) -> dict:
    """PDB -> fast 2D topology schematic SVG directly from HELIX/SHEET records."""
    ss = parse_ss(pdb_path, chain=chain)
    if not ss["ok"]:
        return ss
    svg = topology_svg(
        ss,
        title=title or os.path.splitext(os.path.basename(pdb_path))[0],
        key_residues=key_residues,
    )
    out = out_svg or (os.path.splitext(pdb_path)[0] + "_topology.svg")
    try:
        with open(out, "w", encoding="utf-8") as fh:
            fh.write(svg)
    except OSError as ex:
        return {"ok": False, "error": f"write failed: {ex}", "note": "flag"}
    return {
        "ok": True,
        "svg": os.path.abspath(out),
        "n_helix": ss["n_helix"],
        "n_strand": ss["n_strand"],
        "note": (
            "Fast topology schematic from PDB HELIX/SHEET records (strands in sheet spatial order, "
            "sense-directed arrows; alpha-helices above; chain N->C). For orthogonal-routed "
            "declarative layouts use topology_figure()."
        ),
    }

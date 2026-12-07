"""ESPript/ENDscript-style annotated multiple-sequence-alignment figure — the "Figure 1" sequence panel that
every enzyme-family paper opens with: aligned sequences boxed/coloured by conservation, with the reference
structure's secondary-structure elements (α-helices, β-strands) drawn as glyphs above the alignment.

Grounding — the convention is ESPript's (Robert & Gouet, "Deciphering key features in protein structures with the
new ENDscript server", Nucleic Acids Res. 2014, 42:W320; ESPript: Gouet 1999 Bioinformatics 15:305): strictly
conserved columns = white letter on a solid red box; similar columns (same physicochemical group above a
threshold) = red letter in a light box; secondary structure from the reference PDB drawn on top — helices as
coils/rectangles, strands as arrows, β-turns as TT. Here the SS comes from the PDB HELIX/SHEET records (reused
`topology.parse_ss`), mapped onto the alignment columns via the reference row.

Honesty (flag-not-fabricate): SS is only drawn if a PDB with HELIX/SHEET is supplied (else the alignment renders
without the SS track + a note — never an invented fold). The reference is mapped to the structure by SUBSEQUENCE
MATCHING, not by assuming equal lengths, so a disordered residue just leaves its column without SS instead of
killing the whole track, and a reference spanning SEVERAL chains (a self-cleaving enzyme such as SAMDC) works —
pass `ref_chain="A,B"`. What was mapped is reported in `ss_mapping`, and any shortfall in `ss_note`.
Pure-Python SVG (no matplotlib). LOCAL.
"""
from __future__ import annotations

# physicochemical similarity groups (Clustal-style) — two residues are "similar" if in the same group
_SIM_GROUPS = ["GAVLI", "FYW", "CM", "ST", "KRH", "DENQ", "P"]
_AA2GROUP = {aa: i for i, g in enumerate(_SIM_GROUPS) for aa in g}


def _read_fasta(path: str):
    seqs = []
    name, buf = None, []
    try:
        with open(path) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if line.startswith(">"):
                    if name is not None:
                        seqs.append((name, "".join(buf)))
                    name, buf = line[1:].strip().split()[0] if line[1:].strip() else f"seq{len(seqs)}", []
                elif line:
                    buf.append(line.strip())
        if name is not None:
            seqs.append((name, "".join(buf)))
    except OSError as e:
        return None, str(e)
    return seqs, None


def _column_class(col):
    """Classify an alignment column → 'identity' | 'similar' | 'none' (ignoring gaps), by ESPript convention."""
    res = [c.upper() for c in col if c not in "-.~ "]
    if len(res) < 2:
        return "none"
    if len(set(res)) == 1:
        return "identity"
    # similarity: most-common physicochemical group covers ≥ 70% of non-gap residues
    from collections import Counter
    groups = [_AA2GROUP.get(r, -1) for r in res]
    grp, cnt = Counter(g for g in groups if g >= 0).most_common(1)[0] if any(g >= 0 for g in groups) else (-1, 0)
    return "similar" if cnt / len(res) >= 0.70 else "none"


_AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
        "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
        "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
        "MSE": "M", "SEC": "U", "PYL": "O"}


def _chain_residues(pdb_path: str, chains=None) -> dict:
    """{chain: [(resnum, one_letter), ...]} for the residues the structure actually RESOLVES.

    Read straight from ATOM/HETATM CA records rather than SEQRES: SEQRES is what was crystallised,
    and the gap between the two is the whole problem this module used to trip on.
    """
    out, seen = {}, set()
    want = set(chains) if chains else None
    try:
        with open(pdb_path, encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                if ln[:6] not in ("ATOM  ", "HETATM"):
                    continue
                if ln[12:16].strip() != "CA":
                    continue
                aa = _AA3.get(ln[17:20].strip().upper())
                if not aa:
                    continue
                ch = ln[21:22]
                if want and ch not in want:
                    continue
                key = (ch, ln[22:27])
                if key in seen:
                    continue                       # first altloc only
                seen.add(key)
                try:
                    out.setdefault(ch, []).append((int(ln[22:26]), aa))
                except ValueError:
                    pass
    except OSError:
        return {}
    return out


def _map_ref_to_structure(ref_ungapped: str, chain_res: dict, *, min_coverage: float = 0.8):
    """Map each reference-sequence position to a (chain, resnum) by SUBSEQUENCE MATCHING.

    The old rule was "ungapped length must equal the chain length, else skip". It failed both ways.
    Too strict: a disordered residue is in SEQRES but not in the model, so 3 of the 4 structures to
    hand lost their whole SS track (8RYE -8, 3IWB -3, 2CPP -9; only 1RX1 was
    complete). Too loose: when the lengths happened to agree it mapped 1:1 regardless of SEQUENCE,
    and the module's own fixture — ten ALA in the model, MKAALDEVRG in the reference — had a helix
    pinned to residues that were not there. It also cannot express a reference spanning two chains,
    which is what a self-cleaving enzyme like SAMDC is (3IWB's TmSAMDC = 62-aa beta + 68-aa alpha).

    The gate is per-chain COVERAGE, not per-block length: "is this chain part of this reference?" is
    the question being asked, and a chain that is covered answers it whatever the gaps look like. A
    chain matching less than `min_coverage` of its own resolved residues is rejected entirely rather
    than contributing a few chance positions.

    Returns (mapping {ref_index: (chain, resnum)}, per-chain coverage report).
    """
    import difflib
    mapping, report = {}, {}
    for ch, residues in sorted(chain_res.items()):
        chain_seq = "".join(aa for _, aa in residues)
        if not chain_seq:
            continue
        sm = difflib.SequenceMatcher(None, ref_ungapped, chain_seq, autojunk=False)
        blocks = [b for b in sm.get_matching_blocks() if b.size]
        matched = sum(b.size for b in blocks)
        coverage = matched / len(chain_seq)
        report[ch] = {"resolved": len(residues), "matched_to_reference": matched,
                      "coverage_of_chain": round(coverage, 3),
                      "used": coverage >= min_coverage}
        if coverage < min_coverage:
            continue                       # a different protein, or a chain the reference omits
        for blk in blocks:
            for k in range(blk.size):
                ri, ci = blk.a + k, blk.b + k
                if ri not in mapping:      # first chain to claim a position keeps it
                    mapping[ri] = (ch, residues[ci][0])
    return mapping, report


def _ss_elements(pdb_path: str, chains=None):
    """[(kind, chain, start_resnum, end_resnum)] from the PDB's own HELIX/SHEET records."""
    from . import topology as topo
    want = list(chains) if chains else [None]
    elems, errs = [], []
    for ch in want:
        ss = topo.parse_ss(pdb_path, chain=ch)
        if not ss.get("ok"):
            errs.append(ss.get("error", "no SS"))
            continue
        for h in ss.get("helices", []):
            elems.append(("H", h.get("chain") or ch, h["start"], h["end"]))
        for _sid, strands in (ss.get("sheets") or {}).items():
            for st in strands:
                elems.append(("E", st.get("chain") or ch, st["start"], st["end"]))
    if not elems:
        return None, "; ".join(errs) or "no HELIX/SHEET records"
    return elems, None


def _esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def msa_ss_figure(msa_fasta: str, out_svg: str, pdb_path: str | None = None, ref_id: str | None = None,
                  ref_chain: str | None = None, block: int = 60, ref_start: int = 1,
                  legend: bool = False) -> dict:
    """Aligned FASTA (+ optional reference PDB) → ESPript-style annotated MSA SVG. Reference = ref_id (else row 0);
    its PDB SS is drawn above the alignment. Conserved columns boxed red / similar light. Editable SVG, LOCAL."""
    seqs, err = _read_fasta(msa_fasta)
    if err or not seqs:
        return {"ok": False, "error": f"could not read MSA: {err or 'empty'}", "note": "flag"}
    L = len(seqs[0][1])
    if any(len(s) != L for _, s in seqs):
        return {"ok": False, "error": "sequences are not the same length — input must be an ALIGNED FASTA", "note": "flag"}
    names = [n for n, _ in seqs]
    ref_idx = names.index(ref_id) if (ref_id and ref_id in names) else 0
    ref_seq = seqs[ref_idx][1]

    col_class = ["".join(s[c] for _, s in seqs) for c in range(L)]
    classes = [_column_class(c) for c in col_class]

    # --- map reference PDB secondary structure onto alignment columns ---
    ss_note, ss_report = None, None
    col_ss = ["" for _ in range(L)]        # per-column 'H'|'E'|''
    col_elem = [None for _ in range(L)]    # per-column element id, for the beta1/alpha1 labels
    if pdb_path:
        chains = ([c.strip() for c in ref_chain.split(",") if c.strip()] if ref_chain else None)
        chain_res = _chain_residues(pdb_path, chains)
        elems, sserr = _ss_elements(pdb_path, chains)
        if not chain_res:
            ss_note = f"SS track skipped: no residues read from {pdb_path}"
        elif elems is None:
            ss_note = f"SS track skipped: {sserr}"
        else:
            ref_ungapped = [c for c in ref_seq if c not in "-.~ "]
            mapping, ss_report = _map_ref_to_structure("".join(ref_ungapped), chain_res)
            if not mapping:
                ss_note = ("SS track skipped: the reference sequence does not match any chain of the "
                           "structure (no block of >=6 identical residues). flag-not-fabricate.")
            else:
                ord2col, k = {}, 0
                for c in range(L):
                    if ref_seq[c] not in "-.~ ":
                        ord2col[k] = c
                        k += 1
                # (chain, resnum) -> alignment column, through the matched reference positions
                res2col = {}
                for ri, (ch, rn) in mapping.items():
                    if ri in ord2col:
                        res2col[(ch, rn)] = ord2col[ri]
                # Number the elements along the FIGURE (left to right), not by (chain, resnum):
                # 3IWB's TmSAMDC runs chain B then chain A, so sorting by chain name labelled the
                # C-terminal half beta1.. and the N-terminal half beta4.. — backwards.
                placed = []
                for kind, ch, s_rn, e_rn in elems:
                    cols = [res2col[(ch, rn)] for rn in range(s_rn, e_rn + 1) if (ch, rn) in res2col]
                    if cols:               # an element outside what the reference covers is dropped
                        placed.append((min(cols), kind, cols))
                n_h = n_e = 0
                for _first, kind, cols in sorted(placed):
                    if kind == "H":
                        n_h += 1
                        eid = f"\u03b1{n_h}"
                    else:
                        n_e += 1
                        eid = f"\u03b2{n_e}"
                    for c in cols:
                        col_ss[c] = kind
                        col_elem[c] = eid
                covered = sum(1 for v in col_ss if v)
                ss_report = {"chains": ss_report, "reference_positions_mapped": len(mapping),
                             "reference_length": len(ref_ungapped), "columns_with_ss": covered,
                             "n_helices_drawn": n_h, "n_strands_drawn": n_e}
                if len(mapping) < len(ref_ungapped):
                    ss_note = (f"{len(ref_ungapped) - len(mapping)} of {len(ref_ungapped)} reference "
                               f"residues have no counterpart in the model (disordered, or outside the "
                               f"chains given) — those columns carry no SS, the rest do.")

    # --- reference numbering: alignment column -> the REFERENCE's own residue number ---
    # ESPript rules the alignment with the reference sequence's residue numbers, not column indices;
    # a reader checks "D85" against that ruler, so column numbers would be actively misleading.
    col2refnum, k = {}, 0
    for c in range(L):
        if ref_seq[c] not in "-.~ ":
            k += 1
            col2refnum[c] = k + int(ref_start) - 1

    # contiguous runs of conserved columns get ESPript's blue frame
    frames, c = [], 0
    while c < L:
        if classes[c] in ("identity", "similar"):
            c2 = c
            while c2 < L and classes[c2] in ("identity", "similar"):
                c2 += 1
            frames.append((c, c2))
            c = c2
        else:
            c += 1

    # --- SVG layout ---
    CW, RH = 11, 16                      # column width, row height (monospaced cell)
    left = max(72, int(7.2 * max(len(n) for n in names)) + 16)
    ss_h = 30                            # the SS lane carries a glyph AND its label
    blocks = [(b0, min(b0 + block, L)) for b0 in range(0, L, block)]
    block_gap = 30
    W = left + block * CW + 46
    H = 18 + len(blocks) * (ss_h + (len(seqs) + 1) * RH + block_gap)
    p = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
         f'font-family="DejaVu Sans Mono,Menlo,Consolas,monospace"><rect width="{W}" height="{H}" fill="white"/>']
    y = 16
    for (b0, b1) in blocks:
        # ---- secondary-structure lane -------------------------------------------------------
        gy = y + 16                      # glyph baseline inside the lane
        c = b0
        while c < b1:
            k = col_ss[c]
            if not k:
                c += 1
                continue
            eid = col_elem[c]
            c2 = c
            while c2 < b1 and col_ss[c2] == k and col_elem[c2] == eid:
                c2 += 1
            x, w = left + (c - b0) * CW, (c2 - c) * CW
            if k == "H":
                # ESPript draws a helix as a spring, not a bar: the coil says "alpha" at a glance and
                # its pitch reads as ~3.6 residues per turn.
                period = 3.6 * CW
                amp, steps = 5.0, max(2, int(round(w / (period / 2))))
                seg, up = [f"M{x:.1f},{gy:.1f}"], True
                for i in range(steps):
                    x0 = x + w * i / steps
                    x1 = x + w * (i + 1) / steps
                    seg.append(f"Q{(x0 + x1) / 2:.1f},{gy - amp if up else gy + amp:.1f} {x1:.1f},{gy:.1f}")
                    up = not up
                p.append(f'<path d="{" ".join(seg)}" fill="none" stroke="#1a1a1a" stroke-width="1.6"/>')
            else:
                ah = min(8.0, w)
                p.append(f'<path d="M{x:.1f},{gy-2.5:.1f} L{x+w-ah:.1f},{gy-2.5:.1f} L{x+w-ah:.1f},{gy-6:.1f} '
                         f'L{x+w:.1f},{gy:.1f} L{x+w-ah:.1f},{gy+6:.1f} L{x+w-ah:.1f},{gy+2.5:.1f} '
                         f'L{x:.1f},{gy+2.5:.1f} Z" fill="#1a1a1a"/>')
            if eid and w >= 14:
                p.append(f'<text x="{x + w / 2:.1f}" y="{gy - 9:.1f}" font-size="11" text-anchor="middle" '
                         f'fill="#1a1a1a">{_esc(eid)}</text>')
            c = c2
        y += ss_h
        rows_top = y

        # ---- sequence rows -------------------------------------------------------------------
        for (nm, seq) in seqs:
            # a species prefix (the "Tm" of TmSAMDC) is set in italic, as the journals do
            m = __import__("re").match(r"^([A-Z][a-z])(?=[A-Z])", nm)
            if m:
                p.append(f'<text x="6" y="{y+RH-4}" font-size="11.5" fill="#111">'
                         f'<tspan font-style="italic">{_esc(m.group(1))}</tspan>'
                         f'<tspan font-weight="bold">{_esc(nm[2:])[:14]}</tspan></text>')
            else:
                p.append(f'<text x="6" y="{y+RH-4}" font-size="11.5" font-weight="bold" '
                         f'fill="#111">{_esc(nm)[:16]}</text>')
            for c in range(b0, b1):
                ch = seq[c]
                x = left + (c - b0) * CW
                cls = classes[c]
                if cls == "identity":
                    p.append(f'<rect x="{x}" y="{y}" width="{CW}" height="{RH}" fill="#e8302a"/>')
                    fill, weight = "#ffffff", "bold"
                elif cls == "similar":
                    fill, weight = "#c0392b", "bold"
                else:
                    fill, weight = "#222", "normal"
                if ch not in "-.~ ":
                    p.append(f'<text x="{x+CW/2:.1f}" y="{y+RH-4}" font-size="12" font-weight="{weight}" '
                             f'text-anchor="middle" fill="{fill}">{_esc(ch)}</text>')
                else:
                    p.append(f'<text x="{x+CW/2:.1f}" y="{y+RH-4}" font-size="12" text-anchor="middle" '
                             f'fill="#555">.</text>')
            y += RH

        # ---- ESPript's blue frame around each conserved run ----------------------------------
        for (f0, f1) in frames:
            if f1 <= b0 or f0 >= b1:
                continue
            x0 = left + (max(f0, b0) - b0) * CW
            x1 = left + (min(f1, b1) - b0) * CW
            p.append(f'<rect x="{x0:.1f}" y="{rows_top:.1f}" width="{x1-x0:.1f}" '
                     f'height="{len(seqs)*RH:.1f}" fill="none" stroke="#2b47b8" stroke-width="1.1"/>')

        # ---- ruler in the REFERENCE's residue numbers ----------------------------------------
        for c in range(b0, b1):
            n = col2refnum.get(c)
            if n is None or n % 10:
                continue
            x = left + (c - b0) * CW + CW / 2
            p.append(f'<text x="{x:.1f}" y="{y+10}" font-size="9.5" fill="#111" '
                     f'text-anchor="middle">{n}</text>')
            p.append(f'<text x="{x:.1f}" y="{y+16}" font-size="9" fill="#111" '
                     f'text-anchor="middle">.</text>')
        y += RH + block_gap

    # ESPript puts no legend on the figure — the caption carries it. Opt in when the figure has to
    # stand alone (a slide, a handout) rather than sit under a caption.
    if legend:
        p.append(f'<rect x="{left}" y="2" width="11" height="11" fill="#e8302a"/>'
                 f'<text x="{left+15}" y="11" font-size="10" fill="#111">identical</text>'
                 f'<text x="{left+78}" y="11" font-size="10" font-weight="bold" fill="#c0392b">A</text>'
                 f'<text x="{left+90}" y="11" font-size="10" fill="#111">similar</text>'
                 f'<rect x="{left+140}" y="2" width="11" height="11" fill="none" stroke="#2b47b8"/>'
                 f'<text x="{left+155}" y="11" font-size="10" fill="#111">conserved run</text>')

    p.append("</svg>\n")
    try:
        with open(out_svg, "w") as fh:
            fh.write("".join(p))
    except OSError as e:
        return {"ok": False, "error": f"write failed: {e}", "note": "flag"}
    n_id = sum(1 for c in classes if c == "identity")
    n_sim = sum(1 for c in classes if c == "similar")
    out = {"ok": True, "svg": out_svg, "n_seqs": len(seqs), "n_columns": L, "reference": names[ref_idx],
           "n_identity": n_id, "n_similar": n_sim,
           "ss_track": bool(pdb_path and any(col_ss)),
           "note": "Editable ESPript-style MSA (Robert & Gouet 2014). Conservation is identity + physicochemical "
                   "similarity (≥70% same group); it is NOT a substitute for a curated alignment. VERIFY the "
                   "alignment upstream."}
    if ss_note:
        out["ss_note"] = ss_note
    if ss_report:
        out["ss_mapping"] = ss_report
    return out

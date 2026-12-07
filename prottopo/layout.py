"""Publication-style protein topology figures from a DECLARATIVE spec (`prottopo.topology_figure`).

The sibling `topology.py` draws a fast, data-faithful schematic with one fixed layout and straight
chain lines. This module is the other half: the author says WHERE each element sits (a row/col grid),
and the tool does the rest — orthogonal (right-angled) connector routing that goes AROUND elements
instead of through them, shaded region boxes, per-element naming, residue/terminus annotations and
ligand insets. That split is deliberate: automatic *aesthetic* layout of a topology cartoon is a
research problem (Pro-origami/Dunnart solved a version of it and is no longer maintained), while
"extract faithfully, let the author place, then route and render deterministically" is ordinary
engineering — and it is also what makes the figure reproducible and diffable instead of hand-drawn.

Survey behind that choice: PDBsum still generates topology diagrams for an uploaded PDB
but is a web service with no layout control; Pro-origami's server is gone (the Melbourne account
lapsed) and the tool is unmaintained; TopDraw is a hand sketchpad that computes nothing from
coordinates; 2DProts is a precomputed CATH database; FlatProt (2025) and SSDraw (2023) draw different
things — a 2D *projection* that keeps real geometry, and a linear MSA-registered ribbon. None of them
produces an editable, scripted, idealised topology cartoon locally.

Data in, no invention: elements and sheet order come from `topology.parse_ss` (the PDB's own
HELIX/SHEET records). The grid, the names and the grouping come from the author's spec. Nothing is
guessed: an unplaced element is reported, never dropped or auto-parked somewhere plausible.

Verified against a published figure — PDB 8RYE (AzeJ, Klaubert et al. Nat Commun 16:1348, 2025): the
parser reproduces the paper's own sentence "7-stranded beta-sheet (b3^, b2^, b1^, b4^, b5^, b10v,
b9^)" exactly, including the flipped b10, and its second sheet b6/b7/b8 matches that figure's S6-S8.
"""
from __future__ import annotations

import json
import os
import re

from . import topology as _topo

# ---- geometry defaults (points; 1 pt = 1 SVG user unit here) ---------------------------------------

CELL_W, CELL_H = 86.0, 150.0      # grid cell
STRAND_W = 34.0                   # arrow shaft width
STRAND_H = 108.0                  # arrow total height (head included)
HEAD_H = 26.0                     # arrowhead height
HELIX_W, HELIX_H = 46.0, 86.0     # cylinder
PAD = 46.0                        # canvas margin
LANE = 13.0                       # spacing between parallel connector lanes
CLEAR = 15.0                      # clearance kept around an element when routing

_PALETTE = {
    "strand": "#f2d64b", "strand_edge": "#6b5d12",
    "helix": "#5aa85a", "helix_edge": "#2f6b2f",
    "strand_alt": "#6b7fc7", "strand_alt_edge": "#2f3f78",
    "helix_alt": "#7ec8e3", "helix_alt_edge": "#2f7b96",
    "chain": "#111", "text": "#111", "text_light": "#fff",
}


# ---- spec: build a draft from a structure, then let the author edit it -----------------------------

def ss_from_pymol(pdb_path: str, chain: str | None = None, *, timeout: int = 300) -> dict:
    """Secondary structure for a file that declares none, via the LOCAL PyMOL's `dss`.

    Why this exists: a refined/exported crystal PDB and every AlphaFold model routinely carry no
    HELIX/SHEET records, and `topology.parse_ss` then (correctly) refuses. Uses local PyMOL (`pymol -cq`) when available without requiring mkdssp.

    HONEST LIMIT, and the reason the draft says so: `dss` assigns a per-residue H/S/L state and
    nothing else. It gives no bridge partners, so there is **no sheet grouping and no parallel/
    antiparallel sense** — the two things a topology diagram most depends on. Strands therefore come
    back in one unsorted bucket with sense 0, and grouping them is the author's job. A file that DOES
    declare SHEET records carries that information and must be preferred.

    PyMOL exits 0 after plenty of failures, so the result is verified from the parsed output, never
    from the return code.
    """
    import shutil
    import subprocess
    import tempfile
    pml_bin = shutil.which("pymol")
    if not pml_bin:
        return {"ok": False, "error": "pymol not on PATH",
                "fix": "brew install pymol (or conda install -c conda-forge pymol-open-source)",
                "note": "flag — no secondary structure was computed"}
    if not os.path.isfile(pdb_path):
        return {"ok": False, "error": f"no such file: {pdb_path}", "note": "flag"}
    sel = "m and name CA and polymer" + (f" and chain {chain}" if chain else "")
    script = (f"load {os.path.abspath(pdb_path)}, m\n"
              f"dss m\n"
              f'iterate {sel}, print("SSROW", chain, resi, ss)\n')
    fd, path = tempfile.mkstemp(suffix=".pml", text=True)
    with os.fdopen(fd, "w") as fh:
        fh.write(script)
    try:
        proc = subprocess.run([pml_bin, "-cq", path], capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return {"ok": False, "error": f"pymol dss timed out (>{timeout}s)", "note": "flag"}
    finally:
        try:
            os.remove(path)
        except OSError:
            pass
    rows = []
    for line in (proc.stdout or "").splitlines():
        if not line.startswith("SSROW "):
            continue
        parts = line.split()
        if len(parts) < 3:
            continue
        ch, resi = parts[1], parts[2]
        state = parts[3] if len(parts) > 3 else "L"
        try:
            rows.append((ch, int(resi), state))
        except ValueError:
            continue                      # insertion codes: skipped, and counted below
    if not rows:
        return {"ok": False, "error": "pymol produced no residue states (exit code was not trusted)",
                "log": ((proc.stdout or "") + (proc.stderr or ""))[-400:], "note": "flag"}
    if chain is None:
        first = rows[0][0]
        rows = [r for r in rows if r[0] == first]
        chain = first
    helices, strands = [], []
    run_state, run_start, prev = None, None, None
    def _close():
        if run_state == "H":
            helices.append({"id": f"H{len(helices) + 1}", "chain": chain, "start": run_start, "end": prev})
        elif run_state == "S":
            strands.append({"order": len(strands) + 1, "chain": chain, "start": run_start,
                            "end": prev, "sense": 0})
    for ch, resi, state in rows:
        if state != run_state or (prev is not None and resi != prev + 1):
            _close()
            run_state, run_start = state, resi
        prev = resi
    _close()
    if not helices and not strands:
        return {"ok": False, "error": "pymol dss found no helix or strand in this chain", "note": "flag"}
    return {"ok": True, "helices": helices,
            "sheets": {"PYMOL": strands} if strands else {},
            "n_helix": len(helices), "n_strand": len(strands), "chain": chain,
            "ss_source": "pymol-dss",
            "warning": ("PyMOL `dss` gives per-residue H/S/L only: strands are NOT grouped into sheets "
                        "and have NO parallel/antiparallel sense (sense=0, one bucket). Strand "
                        "DIRECTION in the draft is therefore not evidence — group and orient them "
                        "yourself, or use a PDB that declares SHEET records.")}


def draft_spec(pdb_path: str, *, chain: str | None = None, strand_fmt: str = "S{n}",
               helix_fmt: str = "H{n}", title: str = "", ss_from: str = "auto") -> dict:
    """Structure -> a DRAFT spec the author then edits (the honest half of the job).

    Elements, their residue ranges, each sheet's spatial strand order and each strand's cumulative
    direction all come from the PDB's HELIX/SHEET records. The draft's grid is a first guess only:
    one row per sheet (strands in sheet order), helices on a row below in sequence order. Re-placing
    them is the author's job and the point of the spec.
    """
    if ss_from not in ("auto", "records", "pymol"):
        return {"ok": False, "error": f"ss_from must be auto/records/pymol (got {ss_from!r})"}
    ss = {"ok": False}
    if ss_from in ("auto", "records"):
        ss = _topo.parse_ss(pdb_path, chain=chain)
    if not ss.get("ok") and ss_from in ("auto", "pymol"):
        # A refined/exported crystal PDB or an AlphaFold model usually declares nothing; fall back to
        # PyMOL's dss, which costs no new dependency but cannot group sheets (see ss_from_pymol).
        ss = ss_from_pymol(pdb_path, chain=chain)
    if not ss.get("ok"):
        return ss
    chain = ss.get("chain", chain)
    strands = sorted([dict(s, sheet=sid) for sid, v in ss["sheets"].items() for s in v],
                     key=lambda s: s["start"])
    seq_no = {(s["start"], s["end"]): i + 1 for i, s in enumerate(strands)}
    elements, placement = {}, {}
    row = 0
    for sid, members in ss["sheets"].items():
        up = True
        for col, st in enumerate(members):
            if col > 0 and st["sense"] == -1:
                up = not up          # sense is RELATIVE to the previous strand; direction accumulates
            name = strand_fmt.format(n=seq_no[(st["start"], st["end"])])
            elements[name] = {"kind": "strand", "start": st["start"], "end": st["end"],
                              "sheet": sid, "direction": "up" if up else "down"}
            placement[name] = {"row": row, "col": col}
        row += 1
    for i, h in enumerate(sorted(ss["helices"], key=lambda h: h["start"]), start=1):
        name = helix_fmt.format(n=i)
        elements[name] = {"kind": "helix", "start": h["start"], "end": h["end"]}
        placement[name] = {"row": row, "col": i - 1}
    order = sorted(elements, key=lambda n: elements[n]["start"])
    src = ss.get("ss_source", "pdb-records")
    spec_body = {
        "title": title or os.path.splitext(os.path.basename(pdb_path))[0],
        "source": {"pdb": os.path.abspath(pdb_path), "chain": chain or "(first)", "ss_source": src},
        "elements": elements, "layout": placement, "order": order,
        "regions": [], "annotations": [], "insets": []}
    if src != "pdb-records":
        wrap_layout(spec_body)       # no sheet grouping to preserve -> a readable wrapped grid
        # The arrows would otherwise all point up and SHOW a parallel sheet that was never measured.
        # The caveat travels with the spec, so it cannot be lost between the draft and the figure.
        spec_body["caveats"] = [
            "Strand direction and sheet grouping are NOT from data (PyMOL dss gives per-residue "
            "H/S/L only) - arrows are placeholders, set them yourself."]
    out = {"ok": True, "spec": spec_body, "ss_source": src,
        "note": ("DRAFT: element identity and residue ranges are read from the structure. The row/col "
                 "grid is a placeholder — edit `layout` (and add `regions` / `annotations`) to get a "
                 "publication layout, then render with topology_figure.")}
    if src == "pdb-records":
        out["note"] += " Sheet order and strand direction come from the file's SHEET records."
    else:
        out["warning"] = ss.get("warning", "")
        out["note"] += (" NO SHEET RECORDS in this file: strand grouping and direction are NOT from "
                        "data (see `warning`) — group and orient the strands yourself.")
    return out


def ligand_contacts(pdb_path: str, spec: dict, *, chain: str | None = None,
                    ligands: list | None = None, skip=("HOH", "SO4", "EDO", "GOL", "PEG", "ACT",
                                                       "CL", "NA", "MG", "ZN", "CA", "DMS")) -> dict:
    """Which secondary-structure elements each ligand actually touches, measured from the coordinates.

    `near` on a ligand panel decides where the figure says the ligand binds, and eyeballing that from
    a layout is guessing. This returns, per HETATM residue, the elements sorted by minimum
    heavy-atom distance, so the panel can be tethered to a measured contact and the number quoted.

    Pure/local: reads the file, no network. Elements and their residue ranges come from `spec`.
    """
    import math
    els = (spec or {}).get("elements") or {}
    if not els:
        return {"ok": False, "error": "spec has no elements", "note": "flag"}
    res2el = {}
    for name, el in els.items():
        try:
            lo, hi = int(el["start"]), int(el["end"])
        except (KeyError, TypeError, ValueError):
            continue
        for r in range(lo, hi + 1):
            res2el[r] = name
    if not os.path.isfile(pdb_path):
        return {"ok": False, "error": f"no such file: {pdb_path}", "note": "flag"}
    want = {c.upper() for c in ligands} if ligands else None
    prot, het = [], {}
    with open(pdb_path, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            rec, ch = ln[:6], ln[21:22]
            if chain and ch != chain:
                continue
            if ln[76:78].strip() == "H":
                continue                                   # hydrogens add nothing to a contact list
            try:
                xyz = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
            except ValueError:
                continue
            if rec == "ATOM  ":
                try:
                    prot.append((int(ln[22:26]), xyz))
                except ValueError:
                    pass
            elif rec == "HETATM":
                code = ln[17:20].strip().upper()
                if code in skip or (want and code not in want):
                    continue
                het.setdefault(f"{code}:{ln[22:26].strip()}", {"code": code, "atoms": []})["atoms"].append(xyz)
    if not het:
        return {"ok": False, "error": "no ligand HETATM found (after skipping solvent/ions)",
                "note": "flag — pass ligands=[...] if the code is in the skip list"}
    if not prot:
        return {"ok": False, "error": "no protein ATOM records for that chain", "note": "flag"}
    out = {}
    for key, rec in het.items():
        best = {}
        for resi, p in prot:
            name = res2el.get(resi)
            if not name:
                continue
            d = min(math.dist(p, a) for a in rec["atoms"])
            if name not in best or d < best[name]:
                best[name] = d
        ranked = [{"element": n, "min_dist_A": round(d, 2)}
                  for n, d in sorted(best.items(), key=lambda kv: kv[1])]
        out[key] = {"code": rec["code"], "n_atoms": len(rec["atoms"]), "contacts": ranked[:8],
                    "nearest": ranked[0]["element"] if ranked else None}
    return {"ok": True, "ligands": out, "chain": chain or "(all)",
            "note": "minimum heavy-atom distance from each ligand to each element's residue range. "
                    "Use `nearest` for a panel's `near=` and quote the distance; a tie inside ~0.2 A "
                    "is not a ranking, so pick on chemistry, not on the third decimal."}


def wrap_layout(spec: dict, *, cols: int = 8) -> dict:
    """Replace a spec's `layout` with a readable wrapped grid, in place, and return the spec.

    The default one-row-per-sheet draft is fine for a sheet of 7; a 21-element chain laid out in one
    line comes out nearly 4:1 and unreadable. This wraps the chain into bands of `cols` elements,
    strands on each band's upper row and helices on its lower row, which is also the only honest
    arrangement when there is no sheet grouping to respect (the PyMOL-dss path).
    """
    els = spec.get("elements") or {}
    order = spec.get("order") or sorted(els, key=lambda n: (els[n].get("start") or 0))
    cols = max(1, int(cols))
    layout = {}
    for i, name in enumerate(order):
        band, col = divmod(i, cols)
        row = band * 2 + (0 if els.get(name, {}).get("kind") == "strand" else 1)
        layout[name] = {"row": row, "col": col}
    spec["layout"] = layout
    return spec


def _load_spec(spec) -> dict:
    """Accept a dict, a JSON/YAML path, or a JSON/YAML string. Returns the spec dict or raises ValueError."""
    if isinstance(spec, dict):
        return spec
    if not isinstance(spec, str):
        raise ValueError(f"spec must be a dict, a path, or JSON/YAML text (got {type(spec).__name__})")
    text = spec
    if "\n" not in spec and len(spec) < 4096 and os.path.isfile(spec):
        with open(spec, encoding="utf-8") as fh:
            text = fh.read()
    stripped = text.lstrip()
    if stripped.startswith("{"):
        return json.loads(text)
    try:
        import yaml
    except ImportError as exc:                                    # pragma: no cover - pyyaml is a dep
        raise ValueError("spec looks like YAML but pyyaml is not installed; pass JSON") from exc
    out = yaml.safe_load(text)
    if not isinstance(out, dict):
        raise ValueError("spec did not parse to a mapping")
    return out


def validate_spec(spec) -> dict:
    """Check a spec BEFORE drawing anything. Every problem is reported; nothing is silently repaired.

    This is the flag-not-fabricate gate of this module: an element with no grid cell, two elements in
    one cell, a region naming an element that does not exist, an annotation pointing nowhere. Each of
    those would otherwise turn into a plausible-looking figure that is quietly wrong.
    """
    try:
        sp = _load_spec(spec)
    except (ValueError, json.JSONDecodeError) as exc:
        return {"ok": False, "error": f"cannot read spec: {exc}", "note": "flag"}
    except Exception as exc:                                       # yaml errors
        return {"ok": False, "error": f"cannot read spec: {type(exc).__name__}: {exc}", "note": "flag"}
    elements = sp.get("elements") or {}
    layout = sp.get("layout") or {}
    problems = []
    if not elements:
        problems.append("spec has no `elements`")
    for name, el in elements.items():
        if el.get("kind") not in ("strand", "helix"):
            problems.append(f"element {name!r}: kind must be 'strand' or 'helix' (got {el.get('kind')!r})")
        if el.get("kind") == "strand" and el.get("direction") not in ("up", "down", "left", "right", None):
            problems.append(f"element {name!r}: direction must be up/down/left/right "
                            f"(got {el.get('direction')!r})")
    missing = [n for n in elements if n not in layout]
    if missing:
        problems.append(f"no grid cell for: {', '.join(sorted(missing))} — place them in `layout` "
                        f"(an unplaced element is never auto-parked)")
    unknown = [n for n in layout if n not in elements]
    if unknown:
        problems.append(f"`layout` places unknown element(s): {', '.join(sorted(unknown))}")
    cells = {}
    for name, cell in layout.items():
        if name not in elements:
            continue
        try:
            key = (int(cell["row"]), int(cell["col"]))
        except (KeyError, TypeError, ValueError):
            problems.append(f"layout[{name!r}] needs integer `row` and `col` (got {cell!r})")
            continue
        cells.setdefault(key, []).append(name)
    for key, names in sorted(cells.items()):
        if len(names) > 1:
            problems.append(f"cell row={key[0]} col={key[1]} holds {len(names)} elements "
                            f"({', '.join(sorted(names))}) — they would overlap")
    for i, reg in enumerate(sp.get("regions") or []):
        bad = [m for m in (reg.get("members") or []) if m not in elements]
        if bad:
            problems.append(f"region #{i + 1} ({reg.get('label', '?')}) names unknown element(s): "
                            f"{', '.join(bad)}")
        if not (reg.get("members") or []):
            problems.append(f"region #{i + 1} ({reg.get('label', '?')}) has no members")
    for i, ann in enumerate(sp.get("annotations") or []):
        on = ann.get("on")
        if on is not None and on not in elements:
            problems.append(f"annotation #{i + 1} ({ann.get('label', '?')}) is `on` unknown element {on!r}")
    cav = sp.get("caveats")
    if cav is not None and not (isinstance(cav, list) and all(isinstance(c, str) for c in cav)):
        problems.append("`caveats` must be a list of strings")
    order = sp.get("order") or []
    bad_order = [n for n in order if n not in elements]
    if bad_order:
        problems.append(f"`order` lists unknown element(s): {', '.join(bad_order)}")
    if order and set(order) != set(elements):
        left = sorted(set(elements) - set(order))
        if left:
            problems.append(f"`order` omits: {', '.join(left)} — the chain path would skip them")
    if problems:
        return {"ok": False, "error": f"{len(problems)} problem(s) in the spec", "problems": problems,
                "note": "flag — fix the spec; nothing was drawn"}
    return {"ok": True, "n_elements": len(elements), "n_regions": len(sp.get("regions") or []),
            "n_annotations": len(sp.get("annotations") or []), "spec": sp}


# ---- grid -> canvas geometry ----------------------------------------------------------------------

class Box:
    """A placed element: its rectangle plus the two points the chain enters and leaves by."""

    __slots__ = ("name", "kind", "x", "y", "w", "h", "direction", "orient", "start", "end", "label")

    def __init__(self, name, el, cell):
        self.name = name
        self.kind = el.get("kind")
        self.start, self.end = el.get("start"), el.get("end")
        self.label = el.get("label", name)
        self.direction = el.get("direction", "up")
        self.orient = el.get("orient", "vertical")
        col, row = int(cell["col"]), int(cell["row"])
        cx = PAD + col * CELL_W + CELL_W / 2
        cy = PAD + row * CELL_H + CELL_H / 2
        if self.kind == "strand":
            self.w, self.h = ((STRAND_H, STRAND_W) if self.direction in ("left", "right")
                              else (STRAND_W, STRAND_H))
        elif self.orient == "horizontal":
            self.w, self.h = HELIX_H, HELIX_W
        else:
            self.w, self.h = HELIX_W, HELIX_H
        self.x, self.y = cx - self.w / 2, cy - self.h / 2

    @property
    def cx(self):
        return self.x + self.w / 2

    @property
    def cy(self):
        return self.y + self.h / 2

    def rect(self):
        return (self.x, self.y, self.x + self.w, self.y + self.h)

    def n_point(self):
        """Where the chain ENTERS, and the outward direction there."""
        if self.kind == "strand":
            if self.direction == "right":
                return ((self.x, self.cy), (-1, 0))
            if self.direction == "left":
                return ((self.x + self.w, self.cy), (1, 0))
            return ((self.cx, self.y + self.h), (0, 1)) if self.direction == "up" \
                else ((self.cx, self.y), (0, -1))
        if self.orient == "horizontal":
            return ((self.x, self.cy), (-1, 0))
        return ((self.cx, self.y + self.h), (0, 1))

    def c_point(self):
        """Where the chain LEAVES (a strand's arrowhead), and the outward direction there."""
        if self.kind == "strand":
            if self.direction == "right":
                return ((self.x + self.w, self.cy), (1, 0))
            if self.direction == "left":
                return ((self.x, self.cy), (-1, 0))
            return ((self.cx, self.y), (0, -1)) if self.direction == "up" \
                else ((self.cx, self.y + self.h), (0, 1))
        if self.orient == "horizontal":
            return ((self.x + self.w, self.cy), (1, 0))
        return ((self.cx, self.y), (0, -1))


class _Blocker:
    """A non-element rectangle the router must go around — a ligand panel. Same surface as Box for
    `_seg_hits`. Without this a connector runs straight through a panel, which reads as the chain
    passing through the ligand."""

    __slots__ = ("name", "x", "y", "w", "h")

    def __init__(self, name, x, y, w, h):
        self.name, self.x, self.y, self.w, self.h = name, x, y, w, h

    @property
    def cx(self):
        return self.x + self.w / 2

    @property
    def cy(self):
        return self.y + self.h / 2

    def rect(self):
        return (self.x, self.y, self.x + self.w, self.y + self.h)


# ---- orthogonal routing ----------------------------------------------------------------------------
#
# Every connector is a right-angled polyline that goes AROUND elements. The reason this module exists:
# the straight C->N lines of the simple schematic cross arrows and each other, which is exactly what
# makes a dense fold unreadable. Strategy, cheapest first:
#   1. a direct 3-segment dogleg (out, across, in) when that corridor is clear;
#   2. failing that, a RING LANE — leave the block entirely (top/bottom/left/right), run along a lane
#      outside every element, then come back in. Long-range connections therefore sweep around the
#      outside of the diagram, which is how hand-drawn topology figures read.
# Lanes are allocated per side, widest span outermost, so two connectors never share a line.

def _seg_hits(p, q, boxes, skip, clear=CLEAR):
    """Does the axis-aligned segment p-q pass through any element box (grown by `clear`)?"""
    x1, x2 = sorted((p[0], q[0]))
    y1, y2 = sorted((p[1], q[1]))
    for b in boxes:
        if b.name in skip:
            continue
        bx1, by1, bx2, by2 = b.rect()
        if x1 <= bx2 + clear and x2 >= bx1 - clear and y1 <= by2 + clear and y2 >= by1 - clear:
            return True
    return False


def _path_hits(pts, boxes, skip):
    return any(_seg_hits(pts[i], pts[i + 1], boxes, skip) for i in range(len(pts) - 1))


def _dedupe(pts):
    """Drop repeated points and collapse three collinear points into two."""
    out = []
    for p in pts:
        if not out or (abs(p[0] - out[-1][0]) > 1e-6 or abs(p[1] - out[-1][1]) > 1e-6):
            out.append(p)
    i = 1
    while i < len(out) - 1:
        a, b, c = out[i - 1], out[i], out[i + 1]
        if (abs(a[0] - b[0]) < 1e-6 and abs(b[0] - c[0]) < 1e-6) or \
           (abs(a[1] - b[1]) < 1e-6 and abs(b[1] - c[1]) < 1e-6):
            del out[i]
        else:
            i += 1
    return out


def _channels(boxes, bounds, rings: int = 4):
    """The free corridors between elements: the cell-boundary grid, plus `rings` lanes outside.

    Elements are centred in their grid cell and are narrower/shorter than it, so every cell BOUNDARY
    line runs through empty space. Routing only along these lines is what makes "never crosses an
    element" a property of the construction instead of a hope.
    """
    minx, miny, maxx, maxy = bounds
    xs, ys = set(), set()
    for b in boxes:
        col = round((b.cx - PAD - CELL_W / 2) / CELL_W)
        row = round((b.cy - PAD - CELL_H / 2) / CELL_H)
        xs.update({PAD + col * CELL_W, PAD + (col + 1) * CELL_W})
        ys.update({PAD + row * CELL_H, PAD + (row + 1) * CELL_H})
    for k in range(1, rings + 1):
        xs.update({minx - CLEAR - k * LANE, maxx + CLEAR + k * LANE})
        ys.update({miny - CLEAR - k * LANE, maxy + CLEAR + k * LANE})
    return sorted(xs), sorted(ys)


def _nearest(vals, v, direction):
    """The first corridor line at or beyond `v` in `direction` (-1/0/+1).

    With no corridors at all (a degenerate layout) this returns `v` itself rather than raising: the
    caller then produces a direct stub, `_path_hits` catches that it crosses something, and the
    figure reports the connector as unrouted. An IndexError here would have taken down the whole
    render instead of degrading to a flagged one (caught by its own test).
    """
    if not vals:
        return v
    if direction > 0:
        cand = [x for x in vals if x >= v]
        return cand[0] if cand else vals[-1]
    if direction < 0:
        cand = [x for x in vals if x <= v]
        return cand[-1] if cand else vals[0]
    return min(vals, key=lambda x: abs(x - v))


def _route(a: Box, b: Box, boxes, lanes: dict, bounds, *, xs=None, ys=None) -> list:
    """a's C-terminus to b's N-terminus along the corridor grid: Dijkstra with a turn penalty.

    The corridor grid guarantees the long middle of the path is clear; only the two short stubs that
    leave and enter an element touch an element's own cell, and those are checked explicitly.
    """
    import heapq
    if xs is None or ys is None:
        xs, ys = _channels(boxes, bounds)
    (ax, ay), (adx, ady) = a.c_point()
    (bx, by), (bdx, bdy) = b.n_point()
    skip = {a.name, b.name}
    others = [o for o in boxes if o.name not in skip]

    # stubs: leave/enter perpendicular to the element face, out to the first corridor line
    if adx:
        start = (_nearest(xs, ax + adx * CLEAR, adx), ay)
    else:
        start = (ax, _nearest(ys, ay + ady * CLEAR, ady))
    if bdx:
        goal = (_nearest(xs, bx + bdx * CLEAR, bdx), by)
    else:
        goal = (bx, _nearest(ys, by + bdy * CLEAR, bdy))

    gx = sorted(set(xs) | {start[0], goal[0]})
    gy = sorted(set(ys) | {start[1], goal[1]})
    ix = {v: i for i, v in enumerate(gx)}
    iy = {v: i for i, v in enumerate(gy)}

    def blocked(p, q):
        return _seg_hits(p, q, others, skip)

    s_node, g_node = (ix[start[0]], iy[start[1]]), (ix[goal[0]], iy[goal[1]])
    dist = {(s_node, None): 0.0}
    prev = {}
    pq = [(0.0, s_node, None)]
    seen = set()
    best_end = None
    while pq:
        d, node, came = heapq.heappop(pq)
        if (node, came) in seen:
            continue
        seen.add((node, came))
        if node == g_node:
            best_end = (node, came)
            break
        cx_, cy_ = gx[node[0]], gy[node[1]]
        for axis, step in ((0, -1), (0, 1), (1, -1), (1, 1)):
            nj = (node[0] + step, node[1]) if axis == 0 else (node[0], node[1] + step)
            if not (0 <= nj[0] < len(gx) and 0 <= nj[1] < len(gy)):
                continue
            nxp, nyp = gx[nj[0]], gy[nj[1]]
            if blocked((cx_, cy_), (nxp, nyp)):
                continue
            cost = abs(nxp - cx_) + abs(nyp - cy_) + (0 if came == axis or came is None else 28.0)
            nd = d + cost
            if nd < dist.get((nj, axis), float("inf")):
                dist[(nj, axis)] = nd
                prev[(nj, axis)] = (node, came)
                heapq.heappush(pq, (nd, nj, axis))
    if best_end is None:
        lanes["failed"] = lanes.get("failed", 0) + 1
        return _dedupe([(ax, ay), (ax + adx * CLEAR, ay + ady * CLEAR),
                        (bx + bdx * CLEAR, by + bdy * CLEAR), (bx, by)])
    path, cur = [], best_end
    while cur in prev:
        path.append((gx[cur[0][0]], gy[cur[0][1]]))
        cur = prev[cur]
    path.append(start)
    path.reverse()
    return _dedupe([(ax, ay)] + path + [(bx, by)])


# ---- SVG rendering ---------------------------------------------------------------------------------

def _esc(s) -> str:
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            .replace('"', "&quot;"))


def _cylinder(b: Box, fill: str, edge: str, gid: str) -> list:
    """An alpha-helix as a SOLID CYLINDER, the convention published topology figures use.

    A flat rounded rect reads as a pill and loses the axis; a cylinder shows which way the helix runs
    and sits correctly next to the sheet arrows. Built from a body path closed by the FAR cap's arc
    plus a full near-cap ellipse, with a soft lengthwise highlight so the curvature reads in print.
    `ry` is the perspective squash of the cap (a quarter of the barrel width).
    """
    x1, y1, x2, y2 = b.rect()
    out = []
    if b.orient == "horizontal":
        ry, rx = b.h / 2, b.h / 4          # caps are vertical ellipses at the two ends
        cyl_y = b.cy
        out.append(f'<path d="M{x1 + rx:.1f},{y1:.1f} L{x2 - rx:.1f},{y1:.1f} '
                   f'A{rx:.1f},{ry:.1f} 0 0 1 {x2 - rx:.1f},{y2:.1f} '
                   f'L{x1 + rx:.1f},{y2:.1f} Z" fill="{fill}" stroke="{edge}" stroke-width="2"/>')
        out.append(f'<ellipse cx="{x1 + rx:.1f}" cy="{cyl_y:.1f}" rx="{rx:.1f}" ry="{ry:.1f}" '
                   f'fill="url(#{gid})" stroke="{edge}" stroke-width="2"/>')
        out.append(f'<rect x="{x1 + rx:.1f}" y="{y1 + b.h * 0.16:.1f}" width="{max(0.0, b.w - 2 * rx):.1f}" '
                   f'height="{b.h * 0.20:.1f}" fill="white" fill-opacity="0.28"/>')
    else:
        rx, ry = b.w / 2, b.w / 4          # caps are horizontal ellipses at top and bottom
        out.append(f'<path d="M{x1:.1f},{y1 + ry:.1f} L{x1:.1f},{y2 - ry:.1f} '
                   f'A{rx:.1f},{ry:.1f} 0 0 0 {x2:.1f},{y2 - ry:.1f} '
                   f'L{x2:.1f},{y1 + ry:.1f} Z" fill="{fill}" stroke="{edge}" stroke-width="2"/>')
        out.append(f'<ellipse cx="{b.cx:.1f}" cy="{y1 + ry:.1f}" rx="{rx:.1f}" ry="{ry:.1f}" '
                   f'fill="url(#{gid})" stroke="{edge}" stroke-width="2"/>')
        out.append(f'<rect x="{x1 + b.w * 0.16:.1f}" y="{y1 + ry:.1f}" width="{b.w * 0.20:.1f}" '
                   f'height="{max(0.0, b.h - 2 * ry):.1f}" fill="white" fill-opacity="0.28"/>')
    return out


def _lighten(hex_color: str, amount: float = 0.38) -> str:
    """Blend a colour towards white — the lit cap of the cylinder, derived so it always matches."""
    c = (hex_color or "").strip()
    if not (c.startswith("#") and len(c) in (4, 7)):
        return "#ffffff"
    if len(c) == 4:
        c = "#" + "".join(ch * 2 for ch in c[1:])
    r, g, bl = (int(c[i:i + 2], 16) for i in (1, 3, 5))
    mix = lambda v: int(round(v + (255 - v) * amount))
    return "#%02x%02x%02x" % (mix(r), mix(g), mix(bl))


def _strand_path(b: Box) -> str:
    """An arrow: shaft plus a head at the C-terminal end, pointing the strand's direction."""
    x1, y1, x2, y2 = b.rect()
    if b.direction in ("left", "right"):
        cy, barb = b.cy, (b.h / 2) * 1.75
        if b.direction == "right":
            sx = x2 - HEAD_H
            return (f"M{x1:.1f},{y1:.1f} L{sx:.1f},{y1:.1f} L{sx:.1f},{cy - barb:.1f} "
                    f"L{x2:.1f},{cy:.1f} L{sx:.1f},{cy + barb:.1f} L{sx:.1f},{y2:.1f} L{x1:.1f},{y2:.1f} Z")
        sx = x1 + HEAD_H
        return (f"M{x2:.1f},{y1:.1f} L{sx:.1f},{y1:.1f} L{sx:.1f},{cy - barb:.1f} "
                f"L{x1:.1f},{cy:.1f} L{sx:.1f},{cy + barb:.1f} L{sx:.1f},{y2:.1f} L{x2:.1f},{y2:.1f} Z")
    cx, half = b.cx, b.w / 2
    barb = half * 1.75
    if b.direction == "up":
        sy = y1 + HEAD_H
        return (f"M{x1:.1f},{y2:.1f} L{x1:.1f},{sy:.1f} L{cx - barb:.1f},{sy:.1f} "
                f"L{cx:.1f},{y1:.1f} L{cx + barb:.1f},{sy:.1f} L{x2:.1f},{sy:.1f} L{x2:.1f},{y2:.1f} Z")
    sy = y2 - HEAD_H
    return (f"M{x1:.1f},{y1:.1f} L{x1:.1f},{sy:.1f} L{cx - barb:.1f},{sy:.1f} "
            f"L{cx:.1f},{y2:.1f} L{cx + barb:.1f},{sy:.1f} L{x2:.1f},{sy:.1f} L{x2:.1f},{y1:.1f} Z")


def _smiles_svg(smiles: str, w: float, h: float) -> str | None:
    """SMILES -> the INNER svg of a small structure drawing, via RDKit. None if RDKit is absent.

    Optional by design: this module is otherwise stdlib-only (plus pyyaml), so a host without RDKit
    still renders every topology figure — it just gets an empty ligand panel and a warning saying so,
    never a panel silently drawn with nothing in it.
    """
    try:
        from rdkit import Chem                                   # noqa: PLC0415
        from rdkit.Chem.Draw import rdMolDraw2D                  # noqa: PLC0415
    except ImportError:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    drawer = rdMolDraw2D.MolDraw2DSVG(int(w), int(h))
    opts = drawer.drawOptions()
    opts.clearBackground = False
    opts.bondLineWidth = 2
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    text = drawer.GetDrawingText()
    m = re.search(r"<svg[^>]*>(.*)</svg>", text, flags=re.S)
    return m.group(1) if m else None


def _inset_xy(ins: dict, bounds) -> tuple:
    """Place a ligand panel either on the element grid (row/col, same frame as the elements) or at
    an absolute x/y. The grid form is what keeps a panel next to the site it belongs to when the
    layout is edited."""
    minx, miny, maxx, maxy = bounds
    iw = float(ins.get("w", 190))
    ih = float(ins.get("h", 104))
    if "row" in ins and "col" in ins:
        cx = PAD + int(ins["col"]) * CELL_W + CELL_W / 2
        cy = PAD + int(ins["row"]) * CELL_H + CELL_H / 2
        return cx - iw / 2, cy - ih / 2, iw, ih
    return float(ins.get("x", minx)), float(ins.get("y", miny - 130)), iw, ih


def _render(sp: dict, boxes: dict, routes: list, bounds, *, unrouted: list) -> str:
    minx, miny, maxx, maxy = bounds
    pad_out = PAD + 6 * LANE
    vx0, vy0 = minx - pad_out, miny - pad_out - 24
    vw = (maxx - minx) + 2 * pad_out
    vh = (maxy - miny) + 2 * pad_out + 24
    # A region may colour its own members (element_fill / element_edge): that is how a published
    # figure shows "this sheet is the Rossmann fold and that one the active site" at a glance. An
    # explicit colour on the element itself still wins.
    region_fill, region_edge = {}, {}
    for reg in sp.get("regions") or []:
        for m in reg.get("members") or []:
            if reg.get("element_fill"):
                region_fill[m] = reg["element_fill"]
            if reg.get("element_edge"):
                region_edge[m] = reg["element_edge"]
    els_all = sp.get("elements") or {}
    caps = {}
    for b in boxes.values():
        if b.kind == "helix":
            f = els_all.get(b.name, {}).get("color") or region_fill.get(b.name) or _PALETTE["helix"]
            caps[f"cap_{re.sub(r'[^A-Za-z0-9]', '_', b.name)}"] = (_lighten(f), f)
    P = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{vx0:.1f} {vy0:.1f} {vw:.1f} {vh:.1f}" '
         f'width="{vw:.0f}" height="{vh:.0f}" font-family="Helvetica,Arial,sans-serif">']
    if caps:
        P.append("<defs>")
        for gid, (lit, base) in sorted(caps.items()):
            P.append(f'<linearGradient id="{gid}" x1="0" y1="0" x2="1" y2="1">'
                     f'<stop offset="0" stop-color="{_esc(lit)}"/>'
                     f'<stop offset="1" stop-color="{_esc(base)}"/></linearGradient>')
        P.append("</defs>")
    P.append(f'<rect x="{vx0:.1f}" y="{vy0:.1f}" width="{vw:.1f}" height="{vh:.1f}" fill="white"/>')

    # 1. region boxes, bottom layer — a shaded field behind the elements that belong to it
    for reg in sp.get("regions") or []:
        members = [boxes[m] for m in reg["members"] if m in boxes]
        if not members:
            continue
        pad = float(reg.get("pad", 16))
        rx1 = min(b.x for b in members) - pad
        ry1 = min(b.y for b in members) - pad
        rx2 = max(b.x + b.w for b in members) + pad
        ry2 = max(b.y + b.h for b in members) + pad
        P.append(f'<rect x="{rx1:.1f}" y="{ry1:.1f}" width="{rx2 - rx1:.1f}" height="{ry2 - ry1:.1f}" '
                 f'rx="10" fill="{_esc(reg.get("color", "#f3f3c0"))}" '
                 f'fill-opacity="{float(reg.get("opacity", 0.55)):.2f}" '
                 f'stroke="{_esc(reg.get("stroke", "none"))}"/>')
        if reg.get("label"):
            # Outside the box, above its top-left: inside it the label sat under the first element.
            P.append(f'<text x="{rx1 + 2:.1f}" y="{ry1 - 7:.1f}" font-size="15" font-weight="bold" '
                     f'fill="{_esc(reg.get("stroke") if reg.get("stroke", "none") != "none" else "#6a6a55")}"'
                     f'>{_esc(reg["label"])}</text>')

    # 2. connectors, under the elements so a line meeting an arrow tucks beneath it
    for pts, dashed in routes:
        d = " ".join(("M" if i == 0 else "L") + f"{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        dash = ' stroke-dasharray="7 5"' if dashed else ""
        P.append(f'<path d="{d}" fill="none" stroke="{_PALETTE["chain"]}" stroke-width="2.4" '
                 f'stroke-linejoin="round" stroke-linecap="round"{dash}/>')

    # 3. elements
    for b in boxes.values():
        el = (sp.get("elements") or {}).get(b.name, {})
        if b.kind == "strand":
            fill = el.get("color") or region_fill.get(b.name) or _PALETTE["strand"]
            edge = el.get("edge") or region_edge.get(b.name) or _PALETTE["strand_edge"]
            P.append(f'<path d="{_strand_path(b)}" fill="{_esc(fill)}" stroke="{_esc(edge)}" stroke-width="2"/>')
            ly = (b.cy + 5 if b.direction in ("left", "right")
                  else (b.cy + 18 if b.direction == "up" else b.cy - 6))
        else:
            fill = el.get("color") or region_fill.get(b.name) or _PALETTE["helix"]
            edge = el.get("edge") or region_edge.get(b.name) or _PALETTE["helix_edge"]
            gid = f"cap_{re.sub(r'[^A-Za-z0-9]', '_', b.name)}"
            caps[gid] = (_lighten(fill), fill)
            P.extend(_cylinder(b, _esc(fill), _esc(edge), gid))
            ly = b.cy + 5
        P.append(f'<text x="{b.cx:.1f}" y="{ly:.1f}" text-anchor="middle" font-size="15" '
                 f'font-weight="bold" fill="{_esc(el.get("text") or "#1a1a1a")}">{_esc(b.label)}</text>')

    # 4. annotations
    for ann in sp.get("annotations") or []:
        kind = ann.get("kind", "residue")
        host = boxes.get(ann.get("on"))
        if host is None:
            continue
        where = ann.get("at", "centre")
        ox, oy = float(ann.get("dx", 0)), float(ann.get("dy", 0))
        if where == "start":
            px, py = host.n_point()[0]
        elif where == "end":
            px, py = host.c_point()[0]
        else:
            px, py = host.cx, host.cy
        px, py = px + ox, py + oy
        if kind == "terminus":
            col = ann.get("color") or ("#4a7fd4" if str(ann.get("label", "")).upper().startswith("N") else "#d4663a")
            P.append(f'<rect x="{px - 17:.1f}" y="{py - 15:.1f}" width="34" height="30" rx="4" '
                     f'fill="{_esc(col)}" stroke="#222" stroke-width="1.5"/>')
            P.append(f'<text x="{px:.1f}" y="{py + 6:.1f}" text-anchor="middle" font-size="16" '
                     f'font-weight="bold" fill="{_PALETTE["text_light"]}">{_esc(ann.get("label", ""))}</text>')
        elif kind == "label":
            P.append(f'<text x="{px:.1f}" y="{py:.1f}" text-anchor="middle" font-size="15" '
                     f'font-style="italic" fill="{_esc(ann.get("color", "#333"))}">{_esc(ann.get("label", ""))}</text>')
        else:
            col = ann.get("color") or "#b5342f"
            P.append(f'<text x="{px:.1f}" y="{py:.1f}" text-anchor="middle" font-size="15" '
                     f'font-weight="bold" fill="{_esc(col)}" stroke="white" stroke-width="3.5" '
                     f'paint-order="stroke">{_esc(ann.get("label", ""))}</text>')

    # 5. ligand panels — where the ligand sits in the fold. `near` tethers the panel to the element
    # whose site it occupies, so the figure says WHERE it binds and not merely that it exists.
    for ins in sp.get("insets") or []:
        ix, iy, iw, ih = _inset_xy(ins, bounds)
        near = boxes.get(ins.get("near"))
        if near is not None:
            ex = min(max(near.cx, ix), ix + iw)        # leave from the edge facing the target, not
            ey = min(max(near.cy, iy), iy + ih)        # from the centre (which crosses the panel)
            P.append(f'<line x1="{ex:.1f}" y1="{ey:.1f}" x2="{near.cx:.1f}" y2="{near.cy:.1f}" '
                     f'stroke="#9a7042" stroke-width="2" stroke-dasharray="5 4"/>')
        P.append(f'<rect x="{ix:.1f}" y="{iy:.1f}" width="{iw:.1f}" height="{ih:.1f}" rx="{ih / 2:.1f}" '
                 f'fill="{_esc(ins.get("color", "#e8b887"))}" fill-opacity="0.8" '
                 f'stroke="{_esc(ins.get("stroke", "#b07d45"))}" stroke-width="1.5"/>')
        inner = None
        src = ins.get("svg_file")
        if src and os.path.isfile(src):
            try:
                with open(src, encoding="utf-8") as fh:
                    raw = fh.read()
                raw = re.sub(r"<\?xml.*?\?>", "", raw, flags=re.S)
                raw = re.sub(r"<!DOCTYPE.*?>", "", raw, flags=re.S)
                m = re.search(r"<svg[^>]*>(.*)</svg>", raw, flags=re.S)
                inner = m.group(1) if m else None
            except OSError:
                inner = None              # reported by the caller, never faked
        elif ins.get("smiles"):
            inner = _smiles_svg(ins["smiles"], iw - 16, ih - 16)
        if inner:
            P.append(f'<g transform="translate({ix + 8:.1f},{iy + 8:.1f})">{inner}</g>')
        if ins.get("label"):
            P.append(f'<text x="{ix + iw / 2:.1f}" y="{iy - 9:.1f}" text-anchor="middle" font-size="17" '
                     f'font-weight="bold" fill="#6b4a28">{_esc(ins["label"])}</text>')

    if sp.get("title"):
        P.append(f'<text x="{minx:.1f}" y="{vy0 + 26:.1f}" font-size="19" font-weight="bold" '
                 f'fill="#111">{_esc(sp["title"])}</text>')
    notes = list(sp.get("caveats") or [])
    if unrouted:
        notes.append(f"{len(unrouted)} connector(s) could not be routed clear of an element")
    for i, line in enumerate(notes):
        P.append(f'<text x="{minx:.1f}" y="{maxy + pad_out - 8 - (len(notes) - 1 - i) * 15:.1f}" '
                 f'font-size="12" fill="#b5342f">{_esc(line)}</text>')
    P.append("</svg>")
    return "\n".join(P)


# ---- top level --------------------------------------------------------------------------------------

def topology_figure(spec, *, out_svg: str | None = None) -> dict:
    """Spec (dict / JSON / YAML / path) -> a publication-style topology SVG with orthogonal connectors.

    Refuses on any spec problem rather than drawing something plausible: see validate_spec. Reports
    `unrouted` — connectors the router could not keep clear of every element — instead of quietly
    letting a line cross an arrow, because a crossing line in a topology figure reads as a real
    connection that is not there.
    """
    chk = validate_spec(spec)
    if not chk.get("ok"):
        return chk
    sp = chk["spec"]
    elements, layout = sp["elements"], sp["layout"]
    boxes = {n: Box(n, elements[n], layout[n]) for n in elements}
    minx = min(b.x for b in boxes.values())
    miny = min(b.y for b in boxes.values())
    maxx = max(b.x + b.w for b in boxes.values())
    maxy = max(b.y + b.h for b in boxes.values())
    bounds = (minx, miny, maxx, maxy)

    order = sp.get("order") or sorted(elements, key=lambda n: (elements[n].get("start") or 0))
    dashed = {tuple(d) if isinstance(d, (list, tuple)) else d for d in (sp.get("dashed") or [])}
    # ligand panels are obstacles too, and they can stick out past the elements
    panels = []
    for i, ins in enumerate(sp.get("insets") or []):
        ix, iy, iw, ih = _inset_xy(ins, bounds)
        panels.append(_Blocker(f"inset:{ins.get('label') or i}", ix, iy, iw, ih))
    if panels:
        minx = min([minx] + [p.x for p in panels])
        miny = min([miny] + [p.y for p in panels])
        maxx = max([maxx] + [p.x + p.w for p in panels])
        maxy = max([maxy] + [p.y + p.h for p in panels])
        bounds = (minx, miny, maxx, maxy)

    lanes, routes, unrouted = {}, [], []
    ordered = [boxes[n] for n in order if n in boxes]
    blist = list(boxes.values()) + panels
    xs, ys = _channels(blist, bounds)
    for a, b in zip(ordered, ordered[1:]):
        pts = _route(a, b, blist, lanes, bounds, xs=xs, ys=ys)
        if _path_hits(pts, blist, {a.name, b.name}):
            unrouted.append(f"{a.name}->{b.name}")
        routes.append((pts, (a.name, b.name) in dashed or f"{a.name}->{b.name}" in dashed))

    missing_insets = [i.get("svg_file") for i in (sp.get("insets") or [])
                      if i.get("svg_file") and not os.path.isfile(i["svg_file"])]
    # A SMILES that RDKit cannot draw (absent RDKit, or an unparseable string) leaves an EMPTY panel
    # that still looks like a ligand was shown. Say which, rather than let the panel imply it.
    blank_smiles = [i.get("label") or i["smiles"] for i in (sp.get("insets") or [])
                    if i.get("smiles") and not i.get("svg_file")
                    and _smiles_svg(i["smiles"], 10, 10) is None]
    svg = _render(sp, boxes, routes, bounds, unrouted=unrouted)
    out = out_svg or (re.sub(r"[^A-Za-z0-9_.-]+", "_", sp.get("title") or "topology") + ".svg")
    try:
        with open(out, "w", encoding="utf-8") as fh:
            fh.write(svg)
    except OSError as exc:
        return {"ok": False, "error": f"write failed: {exc}", "note": "flag"}
    res = {"ok": True, "svg": os.path.abspath(out), "n_elements": len(boxes),
           "n_connectors": len(routes), "n_regions": len(sp.get("regions") or []),
           "unrouted": unrouted,
           "note": ("Topology figure from a declarative spec: the grid and the names are the author's, "
                    "the element identities / residue ranges / sheet order came from the PDB. Connectors "
                    "are orthogonal and routed around elements. Editable SVG (live text).")}
    if unrouted:
        res["warning"] = (f"{len(unrouted)} connector(s) still cross an element ({', '.join(unrouted[:6])}"
                          f"{'...' if len(unrouted) > 6 else ''}) — move those elements apart in `layout`; "
                          f"they are drawn, and flagged on the figure, not hidden")
    if missing_insets:
        res["warning_insets"] = f"inset svg_file not found (panel drawn empty): {', '.join(missing_insets)}"
    if blank_smiles:
        res["warning_smiles"] = (f"no structure drawn for {', '.join(blank_smiles)} — RDKit missing or the "
                                 f"SMILES does not parse; the panel is empty, not a depiction")
    return res


def _selftest() -> int:
    """Deterministic offline checks: the router's contract and the spec gate. Exits 0 on success."""
    import tempfile
    bad = 0

    def ck(name, cond):
        nonlocal bad
        print(f"  [{'PASS' if cond else 'FAIL'}] {name}")
        if not cond:
            bad += 1

    els = {"S1": {"kind": "strand", "start": 1, "end": 6, "direction": "up"},
           "S2": {"kind": "strand", "start": 20, "end": 26, "direction": "down"},
           "H1": {"kind": "helix", "start": 40, "end": 55}}
    lay = {"S1": {"row": 0, "col": 0}, "S2": {"row": 0, "col": 1}, "H1": {"row": 1, "col": 0}}
    spec = {"title": "selftest", "elements": els, "layout": lay, "order": ["S1", "S2", "H1"],
            "regions": [{"label": "sheet", "members": ["S1", "S2"], "color": "#eeeeaa"}]}

    ck("validate accepts a complete spec", validate_spec(spec)["ok"])
    ck("unplaced element refused",
       not validate_spec({**spec, "layout": {"S1": {"row": 0, "col": 0}}})["ok"])
    ck("two elements in one cell refused",
       not validate_spec({**spec, "layout": {**lay, "H1": {"row": 0, "col": 0}}})["ok"])
    ck("region naming an unknown element refused",
       not validate_spec({**spec, "regions": [{"label": "x", "members": ["S9"]}]})["ok"])
    ck("annotation on an unknown element refused",
       not validate_spec({**spec, "annotations": [{"kind": "residue", "on": "S9", "label": "D1"}]})["ok"])

    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "t.svg")
        r = topology_figure(spec, out_svg=out)
        ck("figure renders", r["ok"] and os.path.isfile(out))
        svg = open(out, encoding="utf-8").read()
        ck("every element drawn and labelled", all(f">{n}<" in svg for n in els))
        ck("region box drawn", "#eeeeaa" in svg)
        ck("connectors are orthogonal (every segment axis-aligned)", _orthogonal_only(svg))
        ck("no connector crosses an element", r["unrouted"] == [])
        r2 = topology_figure({**spec, "dashed": [["S1", "S2"]]}, out_svg=out)
        ck("dashed connector honoured", r2["ok"] and "stroke-dasharray" in open(out, encoding="utf-8").read())
    print(f"topology_layout selftest: {'OK' if not bad else str(bad) + ' FAILED'}")
    return 1 if bad else 0


def _orthogonal_only(svg: str) -> bool:
    """Every connector segment must be horizontal or vertical — the module's defining property."""
    for d in re.findall(r'<path d="(M[^"]+)" fill="none"', svg):
        pts = [tuple(float(v) for v in p[1:].split(",")) for p in d.split()]
        for p, q in zip(pts, pts[1:]):
            if abs(p[0] - q[0]) > 0.05 and abs(p[1] - q[1]) > 0.05:
                return False
    return True


if __name__ == "__main__":
    raise SystemExit(_selftest())

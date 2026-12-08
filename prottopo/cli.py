"""Command-line interface and deterministic self-test for prottopo."""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

from .layout import _orthogonal_only, draft_spec, ligand_contacts, topology_figure, validate_spec
from .html_report import render_svg_report_html
from .msa import msa_ss_figure
from .topology import parse_ss, topology_diagram


def run_selftest() -> int:
    print("== prottopo selftest ==")
    bad = 0

    def ck(label: str, cond: bool) -> None:
        nonlocal bad
        print(f"  {'PASS' if cond else 'FAIL'}  {label}")
        if not cond:
            bad += 1

    els = {
        "S1": {"kind": "strand", "start": 1, "end": 6, "direction": "up"},
        "S2": {"kind": "strand", "start": 20, "end": 26, "direction": "down"},
        "H1": {"kind": "helix", "start": 40, "end": 55},
    }
    lay = {"S1": {"row": 0, "col": 0}, "S2": {"row": 0, "col": 1}, "H1": {"row": 1, "col": 0}}
    spec = {
        "title": "selftest",
        "elements": els,
        "layout": lay,
        "order": ["S1", "S2", "H1"],
        "regions": [{"label": "sheet", "members": ["S1", "S2"], "color": "#eeeeaa"}],
    }

    ck("validate_spec accepts complete declarative spec", validate_spec(spec)["ok"])
    ck("unplaced element refused", not validate_spec({**spec, "layout": {"S1": {"row": 0, "col": 0}}})["ok"])
    ck("overlapping grid cell refused", not validate_spec({**spec, "layout": {**lay, "H1": {"row": 0, "col": 0}}})["ok"])

    with tempfile.TemporaryDirectory() as td:
        out_topo = str(Path(td) / "topo.svg")
        r = topology_figure(spec, out_svg=out_topo)
        svg = Path(out_topo).read_text(encoding="utf-8")
        ck("topology_figure renders orthogonal live-text SVG", r["ok"] and _orthogonal_only(svg) and r["unrouted"] == [])

        # Synthetic PDB + aligned FASTA for MSA + parse_ss check (strict wwPDB fixed-width columns)
        pdb_lines = [
            f"HELIX  {1:3d} {'H1':>3s} ALA A {12:4d}  ALA A {19:4d}  1                                   8",
            f"SHEET  {1:3d} {'S1':>3s}{2:2d} ALA A{2:4d}  ALA A{7:4d} {0:2d}",
            f"SHEET  {2:3d} {'S1':>3s}{2:2d} ALA A{23:4d}  ALA A{28:4d} {-1:2d}",
        ]
        seq_ref = "MKTIIALSYIFCLVFADYKDDDDKLEVLFQ"
        aa3 = {
            "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY", "H": "HIS",
            "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN",
            "R": "ARG", "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
        }
        for idx, aa in enumerate(seq_ref, start=1):
            pdb_lines.append(
                f"ATOM  {idx:5d}  CA  {aa3[aa]} A{idx:4d}    {idx*3.8:8.3f}   0.000   0.000  1.00 20.00           C"
            )
        pdb_p = Path(td) / "ref.pdb"
        pdb_p.write_text("\n".join(pdb_lines) + "\n", encoding="utf-8")
        ss = parse_ss(str(pdb_p), chain="A")
        ck("parse_ss extracts fixed-width HELIX and SHEET records", ss["ok"] and ss["n_helix"] == 1 and ss["n_strand"] == 2)

        afa_p = Path(td) / "fam.afa"
        afa_p.write_text(
            f">ScRef\n{seq_ref}\n>EcHom1\nMKTIIALSYIFCLVFADYKDDDEKLEVLFR\n>BsHom2\nMKTVIALSYIFCLVFADYKDDDDKIEVLFQ\n",
            encoding="utf-8",
        )
        out_msa = str(Path(td) / "msa.svg")
        m = msa_ss_figure(str(afa_p), out_msa, pdb_path=str(pdb_p), ref_id="ScRef", ref_chain="A")
        ck("msa_ss_figure maps SS track via subsequence coverage", m["ok"] and m["ss_track"] and m["n_identity"] > 20)

    print(f"selftest: {6 - bad}/6 passed")
    return 1 if bad else 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="prottopo", description="Declarative protein topology & ESPript-style MSA SVGs.")
    parser.add_argument("--selftest", action="store_true", help="Run offline self-tests and exit.")
    sub = parser.add_subparsers(dest="cmd")

    p_draft = sub.add_parser("draft", help="Extract draft JSON spec from PDB HELIX/SHEET records.")
    p_draft.add_argument("pdb", help="Input PDB path.")
    p_draft.add_argument("--chain", default=None, help="Chain ID (default: first chain).")
    p_draft.add_argument("-o", "--out", default=None, help="Output JSON spec file.")

    p_fig = sub.add_parser("figure", help="Render orthogonal-routed topology SVG from JSON/YAML spec.")
    p_fig.add_argument("spec", help="Path to JSON/YAML spec.")
    p_fig.add_argument("-o", "--out", required=True, help="Output SVG path.")
    p_fig.add_argument("--html", default=None, help="Optional standalone interactive HTML output path.")

    p_diag = sub.add_parser("diagram", help="Render fast linear sheet-ordered schematic SVG from PDB.")
    p_diag.add_argument("pdb", help="Input PDB path.")
    p_diag.add_argument("--chain", default=None)
    p_diag.add_argument("-o", "--out", required=True, help="Output SVG path.")

    p_msa = sub.add_parser("msa", help="Render ESPript-style annotated MSA SVG (+ optional PDB SS track).")
    p_msa.add_argument("fasta", help="Aligned FASTA path.")
    p_msa.add_argument("-o", "--out", required=True, help="Output SVG path.")
    p_msa.add_argument("--pdb", default=None, help="Optional reference PDB with HELIX/SHEET records.")
    p_msa.add_argument("--ref-id", default=None, help="Reference sequence ID in FASTA.")
    p_msa.add_argument("--ref-chain", default=None, help="Reference chain(s), e.g. 'A' or 'A,B'.")
    p_msa.add_argument("--block", type=int, default=60, help="Columns per alignment block.")
    p_msa.add_argument("--legend", action="store_true", help="Draw conservation legend above alignment.")
    p_msa.add_argument("--html", default=None, help="Optional standalone interactive HTML output path.")

    p_con = sub.add_parser("contacts", help="Rank HETATM ligand contacts to spec secondary-structure elements.")
    p_con.add_argument("pdb", help="Input PDB path.")
    p_con.add_argument("spec", help="Spec JSON/YAML path.")
    p_con.add_argument("--chain", default=None)

    args = parser.parse_args(argv)
    if args.selftest:
        return run_selftest()
    if args.cmd == "draft":
        res = draft_spec(args.pdb, chain=args.chain)
        if not res.get("ok"):
            print(json.dumps(res, indent=2), file=sys.stderr)
            return 1
        txt = json.dumps(res["spec"], indent=2, ensure_ascii=False)
        if args.out:
            Path(args.out).write_text(txt + "\n", encoding="utf-8")
        else:
            print(txt)
        return 0
    if args.cmd == "figure":
        res = topology_figure(args.spec, out_svg=args.out)
        if args.html and res.get("ok"):
            Path(args.html).write_text(render_svg_report_html("Declarative Protein Topology Report", Path(args.out).read_text(encoding="utf-8"), res), encoding="utf-8")
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return 0 if res.get("ok") else 1
    if args.cmd == "diagram":
        res = topology_diagram(args.pdb, out_svg=args.out, chain=args.chain)
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return 0 if res.get("ok") else 1
    if args.cmd == "msa":
        res = msa_ss_figure(
            args.fasta, args.out, pdb_path=args.pdb, ref_id=args.ref_id,
            ref_chain=args.ref_chain, block=args.block, legend=args.legend,
        )
        if args.html and res.get("ok"):
            Path(args.html).write_text(render_svg_report_html("ESPript-Style Annotated MSA Report", Path(args.out).read_text(encoding="utf-8"), res), encoding="utf-8")
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return 0 if res.get("ok") else 1
    if args.cmd == "contacts":
        sp = json.loads(Path(args.spec).read_text(encoding="utf-8"))
        res = ligand_contacts(args.pdb, sp, chain=args.chain)
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return 0 if res.get("ok") else 1

    parser.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

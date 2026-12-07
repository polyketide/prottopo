from __future__ import annotations

import ast
import sys
from pathlib import Path

from prottopo import (
    draft_spec,
    ligand_contacts,
    msa_ss_figure,
    parse_ss,
    topology_diagram,
    topology_figure,
    validate_spec,
    wrap_layout,
)
from prottopo.layout import _orthogonal_only

AA3 = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY", "H": "HIS",
    "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN",
    "R": "ARG", "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
}


def _write_synthetic_pdb(path: Path, *, with_ss: bool = True, include_ligand: bool = False) -> str:
    seq = "MKVAVLGAAGGIGQALALLLKTQLPSGSELSLYDIAHTPGVAADLSHIETKAAVKGYLGPEQLPDCLKGCDVVVIPAGVPRKPGMTRDDLFNTNATIVATLTAACAQHCPEAMICVIANPVNSTIPITAEVFKKHGVYNPNKIFGVTTLDIVRANTFVAELKGLDPARVNVPVIGGHAGKTIIPLISQCTPKVDFPQDQLTALTGRIQEAGTEVVKAKAGAGSATLSMAYAAARFVFSLVDAMNGKEGVVECSFVKSQETECTYFSTPLLLGKKGIEKNLGIGKVSSFEEKMISDAIPELKASIKKGEDFVKTLK"
    seq = seq[:90]
    lines = []
    if with_ss:
        lines.extend([
            f"HELIX  {1:3d} {'H1':>3s} GLY A {11:4d}  LEU A {22:4d}  1                                  12",
            f"HELIX  {2:3d} {'H2':>3s} PRO A {41:4d}  LYS A {54:4d}  1                                  14",
            f"SHEET  {1:3d} {'A':>3s}{3:2d} LYS A{2:4d}  LEU A{7:4d} {0:2d}",
            f"SHEET  {2:3d} {'A':>3s}{3:2d} SER A{28:4d}  ASP A{34:4d} {1:2d}",
            f"SHEET  {3:3d} {'A':>3s}{3:2d} VAL A{68:4d}  PRO A{74:4d} {-1:2d}",
        ])
    atom_no = 1
    for i, aa in enumerate(seq, start=1):
        # Introduce a disordered 3-residue missing loop (residues 60..62 omitted from ATOM)
        if 60 <= i <= 62:
            continue
        x, y, z = float(i * 1.5), float((i % 5) * 1.2), 0.0
        lines.append(f"ATOM  {atom_no:5d}  CA  {AA3[aa]} A{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 18.00           C")
        atom_no += 1
    if include_ligand:
        # Place cofactor NAD near residue 12 (inside H1: 11..22)
        lines.append(f"HETATM{atom_no:5d}  C1  NAD A 501    {12*1.5:8.3f}   0.500   1.200  1.00 15.00           C")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return seq


def test_top_level_imports_are_stdlib_only():
    pkg_dir = Path(__file__).resolve().parents[1] / "prottopo"
    stdlib = sys.stdlib_module_names
    for py in pkg_dir.glob("*.py"):
        tree = ast.parse(py.read_text(encoding="utf-8"))
        # Check module-level imports (optional yaml/rdkit are inside functions)
        for node in tree.body:
            if isinstance(node, ast.Import):
                for alias in node.names:
                    root = alias.name.split(".")[0]
                    assert root in stdlib, f"non-stdlib top-level import {root} in {py.name}"
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                root = node.module.split(".")[0]
                assert root in stdlib, f"non-stdlib top-level from-import {root} in {py.name}"


def test_parse_ss_and_bare_model_refusal(tmp_path: Path):
    bare = tmp_path / "bare.pdb"
    _write_synthetic_pdb(bare, with_ss=False)
    res_bare = parse_ss(str(bare))
    assert not res_bare["ok"]
    assert "no HELIX/SHEET" in res_bare["error"]

    crys = tmp_path / "crys.pdb"
    _write_synthetic_pdb(crys, with_ss=True, include_ligand=True)
    ss = parse_ss(str(crys), chain="A")
    assert ss["ok"] and ss["n_helix"] == 2 and ss["n_strand"] == 3

    diag_svg = tmp_path / "fast.svg"
    dres = topology_diagram(str(crys), out_svg=str(diag_svg), chain="A", key_residues=[{"resi": 31, "label": "D31"}])
    assert dres["ok"] and diag_svg.is_file()
    assert "D31" in diag_svg.read_text(encoding="utf-8")


def test_draft_validate_orthogonal_routing_and_contacts(tmp_path: Path):
    crys = tmp_path / "crys.pdb"
    _write_synthetic_pdb(crys, with_ss=True, include_ligand=True)
    draft = draft_spec(str(crys), chain="A", title="Synthetic Rossmann Core")
    assert draft["ok"]
    spec = draft["spec"]
    assert validate_spec(spec)["ok"]

    con = ligand_contacts(str(crys), spec, chain="A")
    assert con["ok"]
    assert con["ligands"]["NAD:501"]["nearest"] == "H1"

    out_svg = tmp_path / "routed.svg"
    fres = topology_figure(spec, out_svg=str(out_svg))
    assert fres["ok"] and fres["unrouted"] == []
    svg_txt = out_svg.read_text(encoding="utf-8")
    assert _orthogonal_only(svg_txt)

    wrapped = wrap_layout(spec, cols=3)
    assert validate_spec(wrapped)["ok"]


def test_msa_subsequence_matching_across_disordered_gap_and_multichain(tmp_path: Path):
    crys = tmp_path / "crys.pdb"
    ref_seq = _write_synthetic_pdb(crys, with_ss=True)
    #Mutate homologs slightly while keeping conserved blocks
    hom1 = ref_seq[:20] + "A" + ref_seq[21:50] + "V" + ref_seq[51:]
    hom2 = ref_seq[:20] + "G" + ref_seq[21:50] + "I" + ref_seq[51:]
    afa = tmp_path / "aln.afa"
    afa.write_text(f">EcMdh\n{ref_seq}\n>BsMdh\n{hom1}\n>TtMdh\n{hom2}\n", encoding="utf-8")
    out_svg = tmp_path / "msa.svg"
    res = msa_ss_figure(str(afa), str(out_svg), pdb_path=str(crys), ref_id="EcMdh", ref_chain="A", legend=True)
    assert res["ok"] and res["ss_track"]
    # 3 disordered residues (60..62) are cleanly noted without dropping the SS track!
    assert res["ss_mapping"]["reference_positions_mapped"] == len(ref_seq) - 3
    assert "3 of 90 reference residues" in res["ss_note"]
    svg_txt = out_svg.read_text(encoding="utf-8")
    assert "α1" in svg_txt and "β1" in svg_txt

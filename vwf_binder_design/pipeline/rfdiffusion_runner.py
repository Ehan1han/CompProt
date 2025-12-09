from __future__ import annotations

import subprocess
from pathlib import Path
from typing import List

from vwf_binder_design.config import ProjectConfig
from vwf_binder_design.io import pdb_tools


def build_contigs_for_motif_scaffold(cfg: ProjectConfig, target_chain_length: int) -> str:
    """
    Build the RFdiffusion contigs specification string for motif scaffolding.

    This follows the general RFdiffusion motif scaffolding scheme:

    - Chain A (target) is fixed and provided as a single contig of known length.
    - Chain B (binder) has a fixed internal motif segment corresponding to
      cfg.target.motif_residue_indices, with flexible residues before/after.

    The exact syntax may depend on the RFdiffusion version; this function
    intentionally keeps the scheme simple and delegates detailed behavior to
    the external script.
    """

    motif_len = len(cfg.target.motif_residue_indices)
    binder_total = cfg.rfdiffusion.binder_length
    if binder_total < motif_len:
        raise ValueError("binder_length must be >= motif motif length.")

    flanking_total = binder_total - motif_len
    # Split flanking residues evenly before and after motif (off-by-one goes to C-term)
    flank_n = flanking_total // 2
    flank_c = flanking_total - flank_n

    # A simple contig string could look like:
    # "A1-{lenA} B1-{flank_n} B[motif] B1-{flank_c}"
    # Where [motif] indicates fixed residues; the exact syntax may need
    # adjustment by the user according to their RFdiffusion fork.

    contigs = f"A1-{target_chain_length} B1-{flank_n} B[{motif_len}] B1-{flank_c}"
    return contigs


def _prepare_rfdiffusion_input_pdb(cfg: ProjectConfig) -> Path:
    """
    Prepare an input PDB for RFdiffusion containing:

    - Chain A: full vWF A1 target.
    - Chain B: motif fragment from the nanobody, in its original pose.

    Returns
    -------
    Path
        Path to the prepared PDB file.
    """

    structure = pdb_tools.load_structure(cfg.target.pdb_path)
    target_chain_struct = pdb_tools.extract_chain(structure, cfg.target.target_chain_id)
    motif_struct = pdb_tools.extract_motif_fragment(
        structure, cfg.target.motif_chain_id, cfg.target.motif_residue_indices
    )

    # Merge target_chain_struct (chain A) and motif_struct (chain B motif)
    merged = pdb_tools._new_structure_with_single_model("rfdiff_input")  # type: ignore[attr-defined]
    model = next(merged.get_models())

    for ch in target_chain_struct.get_chains():
        model.add(ch.copy())
    for ch in motif_struct.get_chains():
        model.add(ch.copy())

    out_dir = cfg.rfdiffusion.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    input_pdb_path = out_dir / "target_with_motif.pdb"
    pdb_tools.write_structure(merged, input_pdb_path)
    return input_pdb_path


def run_rfdiffusion(cfg: ProjectConfig) -> List[Path]:
    """
    Run RFdiffusion in motif scaffolding mode via external CLI.

    Steps
    -----
    - Prepare an input PDB containing target + motif fragment (chain A + chain B motif).
    - Build contigs string for motif scaffolding.
    - Call the RFdiffusion script with that contigs string, target hotspot,
      and other options from cfg.rfdiffusion.
    - Return a list of paths to generated design PDBs.

    Notes
    -----
    This function assumes that `cfg.rfdiffusion.rf_script_path` points to a valid
    RFdiffusion inference entry point (Python script or CLI). The exact arguments
    may need to be adapted for a particular RFdiffusion fork; this wrapper uses a
    generic interface with positional/flag arguments.
    """

    structure = pdb_tools.load_structure(cfg.target.pdb_path)
    target_len = pdb_tools.get_chain_length(structure, cfg.target.target_chain_id)
    contigs = build_contigs_for_motif_scaffold(cfg, target_len)

    input_pdb = _prepare_rfdiffusion_input_pdb(cfg)
    out_dir = cfg.rfdiffusion.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    hotspots_str = ",".join(str(r) for r in cfg.target.target_hotspot_residues)

    cmd = [
        "python",
        str(cfg.rfdiffusion.rf_script_path),
        "--pdb",
        str(input_pdb),
        "--contigs",
        contigs,
        "--num_designs",
        str(cfg.rfdiffusion.num_designs),
        "--hotspot_residues",
        hotspots_str,
        "--out",
        str(out_dir),
    ]

    if cfg.rfdiffusion.extra_args:
        # naive split; users can pass a simple string of flags
        cmd.extend(cfg.rfdiffusion.extra_args.split())

    subprocess.run(cmd, check=True)

    # Collect PDB outputs (assume RFdiffusion writes PDBs in out_dir with .pdb suffix)
    design_pdbs = sorted(out_dir.glob("*.pdb"))
    return design_pdbs





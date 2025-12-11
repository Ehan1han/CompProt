from __future__ import annotations

import subprocess
from pathlib import Path
from typing import List

from vwf_binder_design.config import ProjectConfig
from vwf_binder_design.io import pdb_tools


def build_contigs_for_motif_scaffold(
    cfg: ProjectConfig, target_start: int, target_end: int
) -> str:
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

    motif_indices = cfg.target.motif_residue_indices
    if not motif_indices:
        raise ValueError("motif_residue_indices must be non-empty for motif scaffolding.")

    motif_len = len(motif_indices)
    binder_total = cfg.rfdiffusion.binder_length
    if binder_total < motif_len:
        raise ValueError("binder_length must be >= motif length.")

    flanking_total = binder_total - motif_len
    # Split flanking residues evenly before and after motif (off-by-one goes to C-term)
    flank_n = flanking_total // 2
    flank_c = flanking_total - flank_n

    # Use RFdiffusion's contig syntax:
    # - A{target_start}-{target_end}/0       : target (receptor) chain A, then chain break (0)
    # - {flank_n}-{flank_n}/B{s}-{e}/{flank_c}-{flank_c} : binder chain to be built around
    #   motif residues B{s}-{e} taken from the input PDB.
    motif_start = min(motif_indices)
    motif_end = max(motif_indices)

    contigs = (
        f"A{target_start}-{target_end}/0 "
        f"{flank_n}-{flank_n}/B{motif_start}-{motif_end}/{flank_c}-{flank_c}"
    )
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
    # Use actual residue numbers on chain A for the contig (RFdiffusion expects
    # residue IDs present in the input PDB, not a 1..N renumbering).
    target_start: int | None = None
    target_end: int | None = None
    for model in structure:
        for chain in model:
            if chain.id == cfg.target.target_chain_id:
                # Only consider standard residues (exclude waters/hetero, which
                # can have very large residue numbers such as HOH A 495).
                resnums = [res.id[1] for res in chain.get_residues() if res.id[0] == " "]
                if resnums:
                    target_start = min(resnums)
                    target_end = max(resnums)
                break
        if target_start is not None:
            break
    if target_start is None or target_end is None:
        raise ValueError(
            f"Could not determine residue range for chain {cfg.target.target_chain_id} "
            f"in PDB {cfg.target.pdb_path}"
        )

    contigs = build_contigs_for_motif_scaffold(cfg, target_start, target_end)

    input_pdb = _prepare_rfdiffusion_input_pdb(cfg)
    out_dir = cfg.rfdiffusion.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    hotspots_str = ",".join(str(r) for r in cfg.target.target_hotspot_residues)

    # RFdiffusion uses Hydra configs rather than a custom argparse CLI.
    # We follow the pattern from their examples (see external/RFdiffusion/examples),
    # passing overrides like:
    #   inference.input_pdb=<pdb>
    #   'contigmap.contigs=[<contig-string>]'
    #   contigmap.length=<len-len>   (optional, left to extra_args)
    #   inference.num_designs=<N>
    cmd = [
        "python",
        str(cfg.rfdiffusion.rf_script_path),
        f"inference.input_pdb={input_pdb}",
        f"contigmap.contigs=[{contigs}]",
        f"inference.output_prefix={out_dir / 'design'}",
        f"inference.num_designs={cfg.rfdiffusion.num_designs}",
    ]

    if cfg.rfdiffusion.extra_args:
        # naive split; users can pass additional hydra overrides as a string
        cmd.extend(cfg.rfdiffusion.extra_args.split())

    subprocess.run(cmd, check=True)

    # Collect PDB outputs (assume RFdiffusion writes PDBs in out_dir with .pdb suffix)
    design_pdbs = sorted(out_dir.glob("*.pdb"))
    return design_pdbs





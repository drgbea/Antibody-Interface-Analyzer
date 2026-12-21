"""IMGT numbering and CDR mapping for antibody structure chains."""
from __future__ import annotations

import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1

from .structure import protein_residues, residue_label

MAPPING_COLUMNS = [
    "antibody_chain", "pdb_residue", "amino_acid", "imgt_position",
    "region", "sequence_index", "chain_type", "numbering_scheme", "cdr_definition",
]


def _align_numbered_sequence_to_structure(numbered_sequence: str,
                                          structure_sequence: str,
                                          min_coverage: float = 0.90) -> dict[int, int]:
    """Map variable-domain sequence indices to observed PDB sequence indices."""
    if not numbered_sequence or not structure_sequence:
        raise ValueError("Cannot map an empty antibody sequence.")
    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -0.5
    alignments = aligner.align(structure_sequence, numbered_sequence)

    def alignment_mapping(alignment):
        mapping: dict[int, int] = {}
        exact_matches = aligned_query = 0
        for target_block, query_block in zip(*alignment.aligned):
            target_start, target_end = map(int, target_block)
            query_start, query_end = map(int, query_block)
            for offset in range(min(target_end - target_start, query_end - query_start)):
                ti, qi = target_start + offset, query_start + offset
                mapping[qi] = ti
                aligned_query += 1
                exact_matches += structure_sequence[ti] == numbered_sequence[qi]
        return mapping, aligned_query, exact_matches

    mapping, aligned_query, exact_matches = alignment_mapping(alignments[0])

    # Repeated sequence motifs can produce equally scoring alignments that map
    # the same numbered residue to different coordinate residues. Do not silently
    # choose one: that could assign an incorrect IMGT position to a contact.
    if len(alignments) > 1:
        alternative_mapping, _, _ = alignment_mapping(alignments[1])
        if alternative_mapping != mapping:
            raise ValueError(
                "Ambiguous sequence-to-structure mapping: multiple optimal "
                "alignments assign numbered residues to different PDB residues."
            )

    coverage = aligned_query / len(numbered_sequence)
    identity = exact_matches / aligned_query if aligned_query else 0.0
    if coverage < min_coverage:
        raise ValueError(
            f"Only {coverage:.1%} of the numbered variable-domain sequence "
            "maps to observed PDB residues; check missing residues or chain selection."
        )
    if identity < 0.95:
        raise ValueError(
            f"Sequence identity in the structural mapping is only {identity:.1%}; "
            "mapping stopped to avoid incorrect residue labels."
        )
    return mapping


def number_antibody_chain(chain, chain_id: str, scheme: str = "imgt",
                          cdr_definition: str = "imgt",
                          use_anarcii: bool = True) -> pd.DataFrame:
    """Number a PDB antibody chain and map positions/CDRs back to PDB residues."""
    try:
        from abnumber import Chain as AbNumberChain
    except ImportError as exc:
        raise ImportError(
            "CDR annotation requires AbNumber and ANARCII. Install requirements.txt "
            "and restart the application."
        ) from exc

    residues = [res for res, _ in protein_residues(chain)]
    if not residues:
        raise ValueError(f"Chain {chain_id!r} contains no standard amino-acid residues.")
    structure_sequence = "".join(seq1(res.resname) for res in residues)
    if "X" in structure_sequence:
        raise ValueError(f"Chain {chain_id!r} contains ambiguous amino acids; numbering stopped.")

    try:
        numbered = AbNumberChain(
            structure_sequence, scheme=scheme, cdr_definition=cdr_definition,
            use_anarcii=use_anarcii,
        )
    except Exception as exc:
        raise ValueError(f"Could not number chain {chain_id!r} with {scheme.upper()}: {exc}") from exc

    numbered_positions = list(numbered)
    numbered_sequence = numbered.seq
    if len(numbered_positions) != len(numbered_sequence):
        raise ValueError("AbNumber returned an inconsistent sequence/position mapping.")
    index_map = _align_numbered_sequence_to_structure(numbered_sequence, structure_sequence)

    rows = []
    for index, (position, aa) in enumerate(numbered_positions):
        if index not in index_map:
            continue
        residue = residues[index_map[index]]
        if seq1(residue.resname) != aa:
            raise ValueError(f"Residue mismatch at chain {chain_id}, {residue_label(residue)}.")
        region = position.get_region()
        if region.startswith("CDR"):
            region = f"CDR-{'H' if numbered.chain_type == 'H' else 'L'}{region[-1]}"
        else:
            region = "Framework"
        rows.append({
            "antibody_chain": chain_id,
            "pdb_residue": residue_label(residue),
            "amino_acid": aa,
            "imgt_position": str(position),
            "region": region,
            "sequence_index": index_map[index] + 1,
            "chain_type": numbered.chain_type,
            "numbering_scheme": scheme.upper(),
            "cdr_definition": cdr_definition.upper(),
        })
    if not rows:
        raise ValueError(f"No numbered residues could be mapped for chain {chain_id!r}.")
    return pd.DataFrame(rows, columns=MAPPING_COLUMNS)


def annotate_contacts_with_cdr(contacts: pd.DataFrame,
                               residue_mapping: pd.DataFrame) -> pd.DataFrame:
    """Add IMGT position and CDR/framework labels to antibody contact rows."""
    required = {"antibody_chain", "antibody_residue"}
    if not required.issubset(contacts.columns):
        raise ValueError(f"Contacts table must contain columns: {sorted(required)}")
    if residue_mapping.empty:
        raise ValueError("Residue mapping is empty.")
    annotated = contacts.merge(
        residue_mapping[["antibody_chain", "pdb_residue", "imgt_position", "region"]],
        left_on=["antibody_chain", "antibody_residue"],
        right_on=["antibody_chain", "pdb_residue"],
        how="left", validate="many_to_one",
    ).drop(columns=["pdb_residue"])
    if annotated["imgt_position"].isna().any():
        missing = annotated.loc[
            annotated["imgt_position"].isna(), ["antibody_chain", "antibody_residue"]
        ].drop_duplicates()
        labels = ", ".join(
            f"{row.antibody_chain}:{row.antibody_residue}" for row in missing.itertuples()
        )
        raise ValueError(f"Some contacting antibody residues could not be mapped to IMGT: {labels}")
    return annotated


def summarize_cdr_contribution(annotated_contacts: pd.DataFrame) -> pd.DataFrame:
    """Count unique antibody residues and residue-pair contacts per region."""
    if annotated_contacts.empty:
        return pd.DataFrame(columns=["region", "unique_antibody_residues", "residue_pair_contacts"])
    required = {"region", "antibody_chain", "antibody_residue"}
    if not required.issubset(annotated_contacts.columns):
        raise ValueError(f"Annotated contacts must contain columns: {sorted(required)}")

    # Residue labels are only unique within a chain: e.g. TYR 30 in the
    # light chain is not the same residue as TYR 30 in the heavy chain.
    pair_counts = (
        annotated_contacts.groupby("region")
        .size()
        .rename("residue_pair_contacts")
    )
    residue_counts = (
        annotated_contacts[["region", "antibody_chain", "antibody_residue"]]
        .drop_duplicates()
        .groupby("region")
        .size()
        .rename("unique_antibody_residues")
    )
    return (
        pd.concat([residue_counts, pair_counts], axis=1)
        .fillna(0)
        .astype(int)
        .reset_index()
        .sort_values("region")
        .reset_index(drop=True)
    )

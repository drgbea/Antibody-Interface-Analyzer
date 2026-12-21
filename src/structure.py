"""PDB loading and chain utilities."""
from pathlib import Path
from Bio.PDB import PDBParser, Structure
from Bio.SeqUtils import seq1


def load_structure(path: str | Path) -> Structure:
    """Parse a PDB file and return its structure object."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"PDB file not found: {path}")
    structure = PDBParser(QUIET=True).get_structure(path.stem or "complex", str(path))
    if not list(structure.get_models()):
        raise ValueError("The PDB file does not contain a coordinate model.")
    return structure


def chain_ids(structure: Structure) -> list[str]:
    """Return chain IDs from the first model."""
    return [chain.id for chain in next(structure.get_models()).get_chains()]


def protein_residues(chain):
    """Yield standard amino-acid residues and their non-hydrogen atoms.

    Bio.PDB resolves disordered atoms to the selected alternate location
    (normally the highest-occupancy conformer); alternate conformers are not
    analyzed as an ensemble.
    """
    for residue in chain.get_residues():
        if residue.id[0] != " ":
            continue
        amino_acid = seq1(residue.resname)
        if amino_acid == "X":
            continue
        atoms = [atom for atom in residue.get_atoms()
                 if atom.element.upper() not in {"H", "D"}]
        if atoms:
            yield residue, atoms


def chain_sequence(chain) -> str:
    """Return standard amino-acid sequence in coordinate order."""
    return "".join(seq1(residue.resname) for residue, _ in protein_residues(chain))


def residue_label(residue) -> str:
    """Return author residue label including any insertion code."""
    _, number, insertion = residue.id
    return f"{residue.resname} {number}{insertion.strip()}"

"""Command-line entry point."""
import argparse
from pathlib import Path

from .contacts import analyze_interface, summarize_interface
from .structure import chain_ids, load_structure


def main():
    parser = argparse.ArgumentParser(description="Analyze antibody–antigen geometric contacts.")
    parser.add_argument("--pdb", required=True, help="Path to a PDB coordinate file")
    parser.add_argument("--light", required=True, help="Antibody light-chain ID")
    parser.add_argument("--heavy", required=True, help="Antibody heavy-chain ID")
    parser.add_argument("--antigen", required=True, help="Antigen-chain ID")
    parser.add_argument("--cutoff", type=float, default=5.0, help="Heavy-atom cutoff in Å")
    parser.add_argument("--out", default="results", help="Output directory")
    args = parser.parse_args()

    try:
        structure = load_structure(args.pdb)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    model = next(structure.get_models())
    available = chain_ids(structure)
    for chain_id in [args.light, args.heavy, args.antigen]:
        if chain_id not in available:
            parser.error(f"Chain {chain_id!r} not present. Available chains: {available}")

    contacts = analyze_interface(model, [args.light, args.heavy], args.antigen, args.cutoff)
    output_dir = Path(args.out)
    output_dir.mkdir(parents=True, exist_ok=True)
    target = output_dir / "residue_contacts.csv"
    contacts.to_csv(target, index=False)
    print(summarize_interface(contacts))
    print(f"Saved: {target}")


if __name__ == "__main__":
    main()

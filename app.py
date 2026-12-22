"""Streamlit interface for Antibody Interface Analyzer."""
from pathlib import Path
import tempfile
import urllib.request

import pandas as pd
import streamlit as st
from Bio.PDB import PDBParser

from src.contacts import analyze_interface, summarize_interface
from src.contributions import summarize_residue_contributions
from src.bsa import calculate_buried_surface_area
from src.interactions import (
    analyze_chemical_interactions, summarize_chemical_interactions,
    annotate_interactions_with_cdr, summarize_chemical_interactions_by_region,
)
from src.numbering import annotate_contacts_with_cdr, number_antibody_chain, summarize_cdr_contribution
from src.structure import chain_ids
from src.input_validation import MAX_PDB_SIZE_BYTES, safe_filename_stem, validate_pdb_id, validate_pdb_size

st.set_page_config(page_title="Antibody Interface Analyzer", layout="wide")
st.title("Antibody Interface Analyzer")
st.caption("Descriptive geometric analysis of antibody–antigen interfaces; not an affinity predictor.")

st.sidebar.header("Structure")
pdb_id_input = st.sidebar.text_input("RCSB PDB ID", value="1N8Z", max_chars=4)
uploaded = st.sidebar.file_uploader(
    "Or upload a PDB file", type=["pdb", "ent"],
    help="Maximum file size: 25 MB.",
)

if uploaded is not None:
    try:
        validate_pdb_size(uploaded.size)
        pdb_bytes = uploaded.getvalue()
        source_name = uploaded.name
        source_stem = safe_filename_stem(source_name)
    except ValueError as exc:
        st.error(str(exc))
        st.stop()
elif pdb_id_input.strip():
    try:
        pdb_id = validate_pdb_id(pdb_id_input)
        with st.spinner(f"Downloading {pdb_id} from RCSB..."):
            url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
            request = urllib.request.Request(url, headers={"User-Agent": "AntibodyInterfaceAnalyzer/0.4"})
            with urllib.request.urlopen(request, timeout=20) as response:
                content_length = response.headers.get("Content-Length")
                if content_length and int(content_length) > MAX_PDB_SIZE_BYTES:
                    raise ValueError("The downloaded PDB exceeds the 25 MB size limit.")
                pdb_bytes = response.read(MAX_PDB_SIZE_BYTES + 1)
        validate_pdb_size(len(pdb_bytes))
        source_name = f"{pdb_id}.pdb"
        source_stem = pdb_id
    except ValueError as exc:
        st.error(str(exc))
        st.stop()
    except Exception as exc:
        st.error(f"Could not download {pdb_id_input.strip()} from RCSB: {exc}")
        st.stop()
else:
    st.info("Enter a valid RCSB PDB ID or upload a PDB file.")
    st.stop()

temp_path = None
try:
    with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as handle:
        handle.write(pdb_bytes)
        temp_path = Path(handle.name)
    structure = PDBParser(QUIET=True).get_structure("complex", str(temp_path))
    models = list(structure.get_models())
    if not models:
        st.error("No coordinate model was found in this PDB file.")
        st.stop()
    model = models[0]
    if len(models) > 1:
        st.warning(
            f"This PDB contains {len(models)} coordinate models. "
            "The current analysis uses only the first model; it does not calculate ensemble averages."
        )
    ids = chain_ids(structure)
    if not ids:
        st.error("No coordinate chains were found in this structure.")
        st.stop()
except Exception as exc:
    st.error(f"Could not parse the PDB structure: {exc}")
    st.stop()
finally:
    if temp_path is not None:
        temp_path.unlink(missing_ok=True)

st.write(f"**Structure:** {source_name}")
st.write(f"**Available chains:** {', '.join(ids)}")
# Use the known author-chain assignments for the two documented case studies.
# For other structures, fall back to the first three available chains.
if {"L", "H", "A"}.issubset(ids):
    light_default, heavy_default, antigen_default = (
        ids.index("L"), ids.index("H"), ids.index("A")
    )
elif {"A", "B", "C"}.issubset(ids):
    light_default, heavy_default, antigen_default = (
        ids.index("A"), ids.index("B"), ids.index("C")
    )
else:
    light_default = 0
    heavy_default = min(1, len(ids) - 1)
    antigen_default = min(2, len(ids) - 1)

c1, c2, c3 = st.columns(3)
with c1:
    light = st.selectbox("Antibody light chain", ids, index=light_default)
with c2:
    heavy = st.selectbox("Antibody heavy chain", ids, index=heavy_default)
with c3:
    antigen = st.selectbox("Antigen chain", ids, index=antigen_default)

cutoff = st.slider("Heavy-atom contact cutoff (Å)", 2.0, 8.0, 5.0, 0.5)
annotate_cdrs = st.checkbox("Annotate antibody contacts with IMGT numbering and CDR regions", value=True)
if len({light, heavy, antigen}) != 3:
    st.warning("Select three different chains.")
    st.stop()

if st.button("Analyze interface", type="primary"):
    try:
        contacts = analyze_interface(model, [light, heavy], antigen, cutoff)
        summary = summarize_interface(contacts)
        st.subheader("Geometric contact summary")
        m1, m2, m3 = st.columns(3)
        m1.metric("Residue-pair contacts", summary["residue_pair_count"])
        m2.metric("Antibody residues involved", summary["antibody_residue_count"])
        m3.metric("Antigen residues involved", summary["antigen_residue_count"])
        st.caption("A contact is a geometric observation, not evidence of favorable binding or high affinity.")

        interactions = pd.DataFrame()
        st.subheader("Candidate chemical interactions")
        try:
            interactions = analyze_chemical_interactions(model, [light, heavy], antigen)
            interaction_summary = summarize_chemical_interactions(interactions)
            i1, i2, i3 = st.columns(3)
            i1.metric("Distance-only H-bond candidates", interaction_summary.get("hydrogen_bond_candidate", 0))
            i2.metric("Salt-bridge candidates", interaction_summary.get("salt_bridge_candidate", 0))
            i3.metric("Hydrophobic contacts", interaction_summary.get("hydrophobic_contact", 0))
            st.caption(
                "Screening based on heavy-atom distance cutoffs (3.5, 4.0 and 4.5 Å, respectively). "
                "Hydrogen-bond candidates are not angle-validated when the PDB lacks explicit hydrogens. "
                "These descriptors are not interaction energies or affinity estimates."
            )
            st.dataframe(interactions, use_container_width=True, hide_index=True)
            st.download_button(
                "Download chemical interaction CSV",
                interactions.to_csv(index=False).encode("utf-8"),
                file_name=f"{source_stem}_chemical_interactions.csv",
                mime="text/csv",
            )
        except Exception as exc:
            st.warning(f"Chemical interaction screening could not be completed: {exc}")

        st.subheader("Buried surface area (BSA)")
        try:
            bsa = calculate_buried_surface_area(model, [light, heavy], antigen)
            b1, b2, b3 = st.columns(3)
            b1.metric("Interface BSA (Å²)", f"{bsa['interface_bsa_A2']:.1f}")
            b2.metric("Total area buried (Å²)", f"{bsa['total_buried_area_A2']:.1f}")
            b3.metric("Complex protein SASA (Å²)", f"{bsa['complex_sasa_A2']:.1f}")
            st.caption(
                "BSA convention: total buried area = SASA(antibody alone) + "
                "SASA(antigen alone) − SASA(complex); interface BSA is half "
                "that value. Shrake–Rupley, 1.4 Å probe, 100 points per atom. "
                "Only standard protein residues are included; glycans and "
                "other non-protein entities are excluded."
            )
            with st.expander("BSA calculation details"):
                st.json(bsa)
        except Exception as exc:
            st.warning(f"BSA calculation could not be completed: {exc}")

        contacts_to_show = contacts
        if annotate_cdrs and not contacts.empty:
            try:
                light_map = number_antibody_chain(model[light], light)
                heavy_map = number_antibody_chain(model[heavy], heavy)
                residue_mapping = pd.concat([light_map, heavy_map], ignore_index=True)
                contacts_to_show = annotate_contacts_with_cdr(contacts, residue_mapping)
                st.success("IMGT numbering and CDR annotation completed.")
                st.subheader("CDR / framework contribution")
                st.dataframe(
                    summarize_cdr_contribution(contacts_to_show),
                    use_container_width=True, hide_index=True,
                )
                st.subheader("Residue-level interface contribution")
                chemical_annotated = (
                    annotate_interactions_with_cdr(interactions, residue_mapping)
                    if not interactions.empty else None
                )
                residue_summary = summarize_residue_contributions(
                    contacts_to_show, chemical_annotated
                )
                st.caption(
                    "Exploratory geometric ranking; not an energetic hotspot score "
                    "or affinity prediction."
                )
                st.dataframe(residue_summary, use_container_width=True, hide_index=True)
                st.download_button(
                    "Download residue-level contribution CSV",
                    residue_summary.to_csv(index=False).encode("utf-8"),
                    file_name=f"{source_stem}_residue_contributions.csv",
                    mime="text/csv",
                )
                if not interactions.empty:
                    chemical_by_cdr = summarize_chemical_interactions_by_region(
                        annotate_interactions_with_cdr(interactions, residue_mapping)
                    )
                    st.subheader("Chemical interactions by CDR")
                    st.dataframe(chemical_by_cdr, use_container_width=True, hide_index=True)
                    st.download_button(
                        "Download CDR-resolved chemical interactions",
                        annotate_interactions_with_cdr(interactions, residue_mapping).to_csv(index=False).encode("utf-8"),
                        file_name=f"{source_stem}_chemical_interactions_by_cdr.csv",
                        mime="text/csv",
                    )
                st.download_button(
                    "Download IMGT residue mapping",
                    residue_mapping.to_csv(index=False).encode("utf-8"),
                    file_name=f"{source_stem}_imgt_mapping.csv",
                    mime="text/csv",
                )
            except Exception as exc:
                st.warning(f"CDR annotation could not be completed: {exc}")
                st.info("The geometric contact analysis is still available below.")

        st.subheader("Residue-pair table")
        st.dataframe(contacts_to_show, use_container_width=True, hide_index=True)
        st.download_button(
            "Download contact analysis CSV",
            contacts_to_show.to_csv(index=False).encode("utf-8"),
            file_name=f"{source_stem}_contacts.csv",
            mime="text/csv",
        )
    except Exception as exc:
        st.error(f"Analysis failed: {exc}")

with st.expander("Scientific limitations"):
    st.markdown("""
    - Only standard amino-acid residues and non-hydrogen atoms are analyzed.
    - Glycans, waters, ions and other ligands are excluded.
    - IMGT numbering is applied to antibody variable domains; mapping back to PDB residues uses sequence alignment and stops if coverage or identity checks fail.
    - CDR boundaries depend on the selected definition; this application uses IMGT numbering and IMGT CDR definitions.
    - Contact counts depend on the cutoff and structure preparation.
    - The application does not predict binding affinity, specificity or therapeutic efficacy.
    """)

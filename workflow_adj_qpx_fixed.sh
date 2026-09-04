#!/usr/bin/env bash
# =============================================================================
#  OpenMS DDA-SILAC workflow
#  PXD003327 three-run triplex test configuration
#
#  Architecture deliberately follows the original RUNS x FRACTIONS workflow:
#    per-file search -> pooled Percolator -> split -> per-file SILAC processing
#    -> fraction-wise alignment/linking -> pooled protein inference -> quantification
# =============================================================================
set -euo pipefail

# =============================================================================
#  Configuration
# =============================================================================
RUNS=( A B C )
FRACTIONS=( 1 )

MZML_DIR="data/centroided"
FASTA="db/ecoli_k12_uniprot_reviewed.fasta"
TD_FASTA="work/ecoli_k12_target_decoy.fasta"
DESIGN="metadata/experimental_design.tsv"

COMET_EXE="/usr/share/OpenMS/THIRDPARTY/Comet/comet.exe"
PERCOLATOR_EXE="/usr/share/OpenMS/THIRDPARTY/Percolator/percolator"

# Triplex SILAC: light / Lys4-Arg6 / Lys8-Arg10
LABELS="[][Lys4,Arg6][Lys8,Arg10]"

MISSED_CLEAVAGES=2
MAX_LABELLED_AAS=2

COMET_VAR_MODS=(
  "Oxidation (M)"
  "Label:2H(4) (K)"
  "Label:13C(6) (R)"
  "Label:13C(6)15N(2) (K)"
  "Label:13C(6)15N(4) (R)"
)

COMET_BINARY_MODS=( 0 1 1 2 2 )

mkdir -p work/perc_split results/qpx

# Check required inputs before starting.
[[ -f "$FASTA" ]] || { echo "Missing FASTA: $FASTA" >&2; exit 1; }
[[ -f "$DESIGN" ]] || { echo "Missing experimental design: $DESIGN" >&2; exit 1; }
[[ -x "$COMET_EXE" ]] || { echo "Missing/non-executable Comet: $COMET_EXE" >&2; exit 1; }
[[ -x "$PERCOLATOR_EXE" ]] || { echo "Missing/non-executable Percolator: $PERCOLATOR_EXE" >&2; exit 1; }

for r in "${RUNS[@]}"; do
  for f in "${FRACTIONS[@]}"; do
    b="${r}_f${f}"
    mzml="${MZML_DIR}/${b}.mzML"
    [[ -f "$mzml" ]] || { echo "Missing centroided mzML: $mzml" >&2; exit 1; }
  done
done

# =============================================================================
#  0. Target-decoy database
# =============================================================================
DecoyDatabase \
  -in "$FASTA" \
  -out "$TD_FASTA" \
  -decoy_string DECOY_ \
  -method reverse

# =============================================================================
#  1-2a. Per (run, fraction): MS2 search + peptide indexing
#
#  The PXD003327 test already starts from centroided mzML, so RAW conversion and
#  PeakPickerHiRes are intentionally skipped here.
# =============================================================================
ALL_ID=()

for r in "${RUNS[@]}"; do
  for f in "${FRACTIONS[@]}"; do
    b="${r}_f${f}"
    mzml="${MZML_DIR}/${b}.mzML"

    CometAdapter \
      -in "$mzml" \
      -database "$TD_FASTA" \
      -out "work/${b}.idXML" \
      -comet_executable "$COMET_EXE" \
      -enzyme Trypsin \
      -missed_cleavages "$MISSED_CLEAVAGES" \
      -precursor_mass_tolerance 10 \
      -precursor_error_units ppm \
      -fragment_mass_tolerance 0.01 \
      -fragment_error_units Da \
      -instrument high_res \
      -fixed_modifications "Carbamidomethyl (C)" \
      -variable_modifications "${COMET_VAR_MODS[@]}" \
      -binary_modifications "${COMET_BINARY_MODS[@]}" \
      -isotope_error off \
      -threads 0

    PeptideIndexer \
      -in "work/${b}.idXML" \
      -fasta "$TD_FASTA" \
      -out "work/${b}.idx.idXML" \
      -decoy_string DECOY_ \
      -decoy_string_position prefix \
      -enzyme:name Trypsin \
      -reindex false \
      -enzyme:specificity full

    ALL_ID+=( "work/${b}.idx.idXML" )
  done
done

# =============================================================================
#  2b. Merge identification results while preserving file origin
# =============================================================================

IDMerger \
    -in "${ALL_ID[@]}" \
    -out work/all.merged.idXML \
    -annotate_file_origin true \
    -merge_proteins_add_PSMs

# =============================================================================
#  2c. Pooled Percolator rescoring
# =============================================================================

PercolatorAdapter \
    -in work/all.merged.idXML \
    -out work/all.perc.idXML \
    -use_subprocess true \
    -percolator_executable "$PERCOLATOR_EXE" \
    -enzyme trypsin \
    -score_type pep \
    -peptide_level_fdrs \
    -out_pin work/all.tsv


# Split pooled result back into its original files
mkdir -p work/perc_split

IDRipper \
    -in work/all.perc.idXML \
    -out work/perc_split/

# =============================================================================
#  3-5. Per (run, fraction): PSM filter, SILAC feature detection, ID mapping,
#       conflict handling and multiplex resolution
# =============================================================================
for r in "${RUNS[@]}"; do
  for f in "${FRACTIONS[@]}"; do
    b="${r}_f${f}"
    mzml="${MZML_DIR}/${b}.mzML"

    # IDRipper outputs ${b}.idXML for each original mzML basename.
    IDFilter \
      -in "work/perc_split/${b}.idXML" \
      -out "work/${b}.filt.idXML" \
      -score:psm 0.01

    FeatureFinderMultiplex \
      -in "$mzml" \
      -out "work/${b}.features.featureXML" \
      -out_multiplets "work/${b}.multiplets.consensusXML" \
      -out_blacklist "work/${b}.blacklist.mzML" \
      -algorithm:labels "$LABELS" \
      -algorithm:charge 1:4 \
      -algorithm:isotopes_per_peptide 3:6 \
      -algorithm:rt_typical 40 \
      -algorithm:mz_tolerance 6 \
      -algorithm:mz_unit ppm \
      -algorithm:max_nr_labelled_aas "$MAX_LABELLED_AAS" \
      -algorithm:spectrum_type centroid \
      -algorithm:knock_out

    IDMapper \
      -id "work/${b}.filt.idXML" \
      -in "work/${b}.multiplets.consensusXML" \
      -out "work/${b}.mapped.consensusXML" \
      -rt_tolerance 5 \
      -mz_tolerance 10 \
      -mz_measure ppm \
      -mz_reference precursor \
      -consensus:use_subelements \
      -consensus:annotate_ids_with_subelements

    IDConflictResolver \
      -in "work/${b}.mapped.consensusXML" \
      -out "work/${b}.conflict_resolved.consensusXML" \
      -resolve_method best_score \
      -resolve_between_features off

    MultiplexResolver \
      -in "work/${b}.conflict_resolved.consensusXML" \
      -in_blacklist "work/${b}.blacklist.mzML" \
      -out "work/${b}.resolved.consensusXML" \
      -out_conflicts "work/${b}.conflicts.consensusXML" \
      -algorithm:labels "$LABELS" \
      -algorithm:max_nr_labelled_aas "$MAX_LABELLED_AAS" \
      -algorithm:mass_tolerance 0.1 \
      -algorithm:mz_tolerance 10 \
      -algorithm:rt_tolerance 5

    # Final per-map ID cleanup required before QPX export. MultiplexResolver can
    # change/reconstruct multiplets, so clean identification conflicts once more
    # after resolution rather than relying only on the pre-resolver cleanup.
    IDConflictResolver \
      -in "work/${b}.resolved.consensusXML" \
      -out "work/${b}.clean.consensusXML" \
      -resolve_method best_score \
      -resolve_between_features off

    # FeatureFinderMultiplex 3.6 nightly writes generic column labels
    # ("label 0", "label 1", "label 2"). QPX expects canonical SILAC channel
    # labels. Replace only the consensus-map header labels; feature data are not
    # modified. The empty/light channel is represented as "no_label".
    sed -i \
      -e 's/label="label 0"/label="no_label"/g' \
      -e 's/label="label 1"/label="Lys4,Arg6"/g' \
      -e 's/label="label 2"/label="Lys8,Arg10"/g' \
      "work/${b}.clean.consensusXML"
  done
done

# =============================================================================
#  6. Link -- ONE FRACTION AT A TIME
#
#  Only equivalent fractions across runs are aligned and linked.
# =============================================================================

LINKED=()

for f in "${FRACTIONS[@]}"; do

    ALIGN_FEATURES=()
    TRAFOS=()
    ALIGNED_CONSENSUS=()

    for r in "${RUNS[@]}"; do
        b="${r}_f${f}"

        ALIGN_FEATURES+=( "work/${b}.features.featureXML" )
        TRAFOS+=( "work/${b}.trafoXML" )
        ALIGNED_CONSENSUS+=( "work/${b}.aligned.consensusXML" )
    done

    # Derive RT transformations from the featureXML maps
    MapAlignerPoseClustering \
        -in "${ALIGN_FEATURES[@]}" \
        -trafo_out "${TRAFOS[@]}"

    # Apply each transformation to the corresponding resolved SILAC map
    for i in "${!RUNS[@]}"; do
        r="${RUNS[$i]}"
        b="${r}_f${f}"

        MapRTTransformer \
            -in "work/${b}.clean.consensusXML" \
            -out "work/${b}.aligned.consensusXML" \
            -trafo_in "${TRAFOS[$i]}"
    done

    # Link the aligned SILAC consensus maps across runs.
    # If only one run exists for this fraction, pass it through unchanged because
    # FeatureLinkerUnlabeledQT requires at least two input maps.
    if (( ${#ALIGNED_CONSENSUS[@]} == 1 )); then
        cp "${ALIGNED_CONSENSUS[0]}" "work/linked_f${f}.consensusXML"
    else
        FeatureLinkerUnlabeledQT \
            -in "${ALIGNED_CONSENSUS[@]}" \
            -out "work/linked_f${f}.consensusXML" \
            -keep_subelements \
            -algorithm:use_identifications
    fi

    LINKED+=( "work/linked_f${f}.consensusXML" )
done

# Merge different fractions column-wise. With FRACTIONS=(1), simply copy through.
if (( ${#LINKED[@]} == 1 )); then
  cp "${LINKED[0]}" work/linked.consensusXML
else
  FileMerger \
    -in "${LINKED[@]}" \
    -out work/linked.consensusXML \
    -append_method append_cols
fi

# =============================================================================
#  7. Protein inference + picked protein FDR
#
#  Uses the UNFILTERED pooled Percolator result and is intentionally independent
#  of whether a peptide obtained a quantifiable SILAC multiplet.
# =============================================================================
ProteinInference \
  -in work/all.perc.idXML \
  -out work/proteins.idXML \
  -merge_runs all \
  -protein_fdr true \
  -picked_fdr true \
  -picked_decoy_string DECOY_ \
  -picked_decoy_prefix prefix \
  -Algorithm:score_type PEP \
  -Algorithm:score_aggregation_method best \
  -Algorithm:min_peptides_per_protein 2 \
  -Algorithm:annotate_indistinguishable_groups true \
  -Algorithm:greedy_group_resolution \
  -Algorithm:use_shared_peptides true

IDFilter \
  -in work/proteins.idXML \
  -out work/protein_groups.idXML \
  -score:protein 0.01 \
  -remove_decoys \
  -delete_unreferenced_peptide_hits

# =============================================================================
#  8. Protein/peptide quantification + mzTab + QPX export
# =============================================================================
ProteinQuantifier \
  -in work/linked.consensusXML \
  -protein_groups work/protein_groups.idXML \
  -design "$DESIGN" \
  -method top \
  -top:N 3 \
  -top:aggregate median \
  -fractions:aggregate sum \
  -peptide_out results/peptides.csv \
  -out results/proteins.csv \
  -mztab results/result.mzTab \
  -out_qpx results/qpx/

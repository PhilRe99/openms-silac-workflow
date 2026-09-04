#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   bash workflow_single_file_autom_metadata.sh \
#     <input.mzML> <database.fasta> <silac_metadata.tsv>

# -----------------------------
# Input arguments
# -----------------------------
if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <input.mzML> <database.fasta> <silac_metadata.tsv>" >&2
    exit 1
fi

INPUT_MZML="$1"
FASTA_DB="$2"
SILAC_METADATA="$3"

# -----------------------------
# Validate external inputs
# -----------------------------
if [[ ! -f "$INPUT_MZML" ]]; then
    echo "ERROR: Input mzML not found: $INPUT_MZML" >&2
    exit 1
fi

if [[ ! -f "$FASTA_DB" ]]; then
    echo "ERROR: Input FASTA DB not found: $FASTA_DB" >&2
    exit 1
fi

if [[ ! -f "$SILAC_METADATA" ]]; then
    echo "ERROR: SILAC metadata not found: $SILAC_METADATA" >&2
    exit 1
fi

if [[ "$INPUT_MZML" != *.mzML ]]; then
    echo "ERROR: Expected an .mzML input: $INPUT_MZML" >&2
    exit 1
fi

if [[ "$FASTA_DB" != *.fasta && "$FASTA_DB" != *.fa && "$FASTA_DB" != *.faa ]]; then
    echo "ERROR: Expected a FASTA input (.fasta, .fa, or .faa): $FASTA_DB" >&2
    exit 1
fi

# -----------------------------
# Derive names for workflow-owned outputs
# -----------------------------
BASENAME="$(basename "$INPUT_MZML")"
BASENAME="${BASENAME%.mzML}"

DB_FILENAME="$(basename "$FASTA_DB")"
DB_BASENAME="${DB_FILENAME%.*}"

mkdir -p work metadata results results/qpx

CENTROIDED_MZML="work/${BASENAME}.centroided.mzML"
TARGET_DECOY_DB="work/${DB_BASENAME}_target_decoy.fasta"
EXPERIMENTAL_DESIGN="metadata/experimental_design_${BASENAME}.tsv"
SILAC_CONFIG="metadata/silac_config_${BASENAME}.json"

# -----------------------------
# Detect profile vs centroided data
# -----------------------------
FILEINFO_OUTPUT="$(FileInfo -in "$INPUT_MZML")"

if grep -q "Profile (Profile)" <<< "$FILEINFO_OUTPUT"; then
    echo "Profile spectra detected. Running PeakPickerHiRes..."

    PeakPickerHiRes \
      -in "$INPUT_MZML" \
      -out "$CENTROIDED_MZML"

    ANALYSIS_MZML="$CENTROIDED_MZML"

elif grep -q "Centroid (Centroid)" <<< "$FILEINFO_OUTPUT"; then
    echo "Centroided spectra detected. Skipping PeakPickerHiRes."
    ANALYSIS_MZML="$INPUT_MZML"

else
    echo "ERROR: Could not determine spectrum type from FileInfo." >&2
    exit 1
fi

echo "Analysis mzML: $ANALYSIS_MZML"

# -----------------------------
# Parse SILAC metadata
# -----------------------------
python3 parse_silac_metadata.py \
  "$SILAC_METADATA" \
  "$SILAC_CONFIG"

FFM_LABELS="$(
    python3 -c '
import json
import sys

with open(sys.argv[1]) as handle:
    config = json.load(handle)

print(config["ffm_labels"])
' "$SILAC_CONFIG"
)"

echo "Using SILAC labels: $FFM_LABELS"

# -----------------------------
# Experimental design
# NOTE: still triplex-specific for now; we will automate this from the
# SILAC metadata in the next step.
# -----------------------------
printf "Fraction_Group\tFraction\tSpectra_Filepath\tLabel\tSample\tMSstats_Condition\n" > "$EXPERIMENTAL_DESIGN"
printf "1\t1\t%s\t1\t1\tlight\n"  "$ANALYSIS_MZML" >> "$EXPERIMENTAL_DESIGN"
printf "1\t1\t%s\t2\t2\tmedium\n" "$ANALYSIS_MZML" >> "$EXPERIMENTAL_DESIGN"
printf "1\t1\t%s\t3\t3\theavy\n"  "$ANALYSIS_MZML" >> "$EXPERIMENTAL_DESIGN"

# -----------------------------
# Create target-decoy database
# -----------------------------
DecoyDatabase \
  -in "$FASTA_DB" \
  -out "$TARGET_DECOY_DB" \
  -method reverse

# -----------------------------
# Peptide identification
# -----------------------------
# SILAC variable modifications are still hardcoded here for now.
# They will be generated from the same metadata in a later step.
CometAdapter \
  -in "$ANALYSIS_MZML" \
  -database "$TARGET_DECOY_DB" \
  -out "work/${BASENAME}.comet.idXML" \
  -comet_executable /usr/share/OpenMS/THIRDPARTY/Comet/comet.exe \
  -enzyme Trypsin \
  -missed_cleavages 2 \
  -precursor_mass_tolerance 10 \
  -precursor_error_units ppm \
  -fragment_mass_tolerance 0.01 \
  -fragment_error_units Da \
  -fixed_modifications "Carbamidomethyl (C)" \
  -variable_modifications \
    "Oxidation (M)" \
    "Label:2H(4) (K)" \
    "Label:13C(6) (R)" \
    "Label:13C(6)15N(2) (K)" \
    "Label:13C(6)15N(4) (R)" \
  -binary_modifications 0 1 1 2 2 \
  -reindex false \
  -threads 0

# -----------------------------
# Peptide indexing
# -----------------------------
PeptideIndexer \
  -in "work/${BASENAME}.comet.idXML" \
  -fasta "$TARGET_DECOY_DB" \
  -out "work/${BASENAME}.comet.indexed.idXML" \
  -decoy_string DECOY_ \
  -decoy_string_position prefix \
  -enzyme:name Trypsin \
  -enzyme:specificity full


PSMFeatureExtractor \
  -in "work/${BASENAME}.comet.indexed.idXML" \
  -out "work/${BASENAME}.comet.features.idXML"

# -----------------------------
# PSM rescoring
# -----------------------------
PercolatorAdapter \
  -in "work/${BASENAME}.comet.features.idXML" \
  -out "work/${BASENAME}.percolator.idXML" \
  -use_subprocess true \
  -percolator_executable /usr/share/OpenMS/THIRDPARTY/Percolator/percolator \
  -peptide_level_fdrs \


IDFilter \
  -in "work/${BASENAME}.percolator.idXML" \
  -out "work/${BASENAME}.percolator.fdr01.idXML" \
  -score:psm 0.01

# -----------------------------
# SILAC feature detection
# -----------------------------
FeatureFinderMultiplex \
  -in "$ANALYSIS_MZML" \
  -out "work/${BASENAME}.ffm.featureXML" \
  -out_multiplets "work/${BASENAME}.ffm.consensusXML" \
  -out_blacklist "work/${BASENAME}.ffm.blacklist.mzML" \
  -algorithm:labels "$FFM_LABELS" \
  -algorithm:charge 1:4 \
  -algorithm:isotopes_per_peptide 3:6 \
  -algorithm:rt_typical 40 \
  -algorithm:mz_tolerance 6 \
  -algorithm:mz_unit ppm \
  -algorithm:max_nr_labelled_aas 2 \
  -algorithm:spectrum_type centroid

# -----------------------------
# Identification mapping
# -----------------------------
IDMapper \
  -in "work/${BASENAME}.ffm.consensusXML" \
  -id "work/${BASENAME}.percolator.fdr01.idXML" \
  -out "work/${BASENAME}.mapped.consensusXML" \
  -rt_tolerance 5 \
  -mz_tolerance 10 \
  -mz_measure ppm \
  -mz_reference precursor \
  -consensus:use_subelements \
  -consensus:annotate_ids_with_subelements

IDConflictResolver \
  -in "work/${BASENAME}.mapped.consensusXM" \
  -out "work/${BASENAME}.resolved.consensusXML" \

# -----------------------------
# Resolve SILAC multiplex structure
# -----------------------------
MultiplexResolver \
  -in "work/${BASENAME}.resolved.consensusXML" \
  -in_blacklist "work/${BASENAME}.ffm.blacklist.mzML" \
  -out "work/${BASENAME}.conflict_resolved.consensusXML" \
  -out_conflicts "work/${BASENAME}.conflicts.consensusXML" \
  -algorithm:labels "$FFM_LABELS" \
  -algorithm:max_nr_labelled_aas 2 \
  -algorithm:mass_tolerance 0.1 \
  -algorithm:mz_tolerance 10 \
  -algorithm:rt_tolerance 5

# -----------------------------
# Protein inference and FDR
# -----------------------------
ProteinInference \
  -in "work/${BASENAME}.percolator.fdr01.idXML" \
  -out "work/${BASENAME}.proteins.idXML" \
  -protein_fdr true \
  -picked_decoy_string DECOY_ \
  -picked_decoy_prefix prefix \
  -Algorithm:score_type q-value \
  -Algorithm:min_peptides_per_protein 2 \
  -Algorithm:annotate_indistinguishable_groups true \
  -Algorithm:greedy_group_resolution \
  -Algorithm:treat_charge_variants_separately false \
  -Algorithm:treat_modification_variants_separately false 

IDFilter \
  -in "work/${BASENAME}.proteins.idXML" \
  -out "work/${BASENAME}.protein_groups.idXML" \
  -score:protein 0.01 \
  -remove_decoys \
  -delete_unreferenced_peptide_hits

# -----------------------------
# Protein quantification + QPX
# -----------------------------
ProteinQuantifier \
  -in "work/${BASENAME}.conflict_resolved.consensusXML" \
  -protein_groups "work/${BASENAME}.protein_groups.idXML" \
  -design "$EXPERIMENTAL_DESIGN" \
  -method top \
  -top:N 3 \
  -top:aggregate median \
  -peptide_out "results/${BASENAME}.peptides.csv" \
  -out "results/${BASENAME}.proteins.csv" \
  -mztab "results/${BASENAME}.mzTab" \
  -out_qpx results/qpx/

echo "done"

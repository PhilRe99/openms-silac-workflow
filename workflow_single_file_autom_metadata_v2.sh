#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   bash workflow_single_file_autom_metadata_v2.sh \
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

QPX_DIR="results/qpx/${BASENAME}"

mkdir -p work metadata results "$QPX_DIR"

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

#########################################################################
#AI

# -----------------------------
# Parse SILAC metadata
# -----------------------------
python3 parse_silac_metadata_v2.py \
  "$SILAC_METADATA" \
  "$SILAC_CONFIG"

# Read scalar FFM label string from the generated JSON.
FFM_LABELS="$(
    python3 -c '
import json
import sys
with open(sys.argv[1]) as handle:
    print(json.load(handle)["ffm_labels"])
' "$SILAC_CONFIG"
)"

# Read JSON arrays into Bash arrays, one item per line.
mapfile -t CHANNEL_NAMES < <(
    python3 -c '
import json
import sys
with open(sys.argv[1]) as handle:
    config = json.load(handle)
for channel in config["channels"]:
    print(channel["name"])
' "$SILAC_CONFIG"
)

mapfile -t COMET_LABEL_MODS < <(
    python3 -c '
import json
import sys
with open(sys.argv[1]) as handle:
    config = json.load(handle)
for modification in config["comet_label_modifications"]:
    print(modification)
' "$SILAC_CONFIG"
)

mapfile -t COMET_LABEL_BINARY_GROUPS < <(
    python3 -c '
import json
import sys
with open(sys.argv[1]) as handle:
    config = json.load(handle)
for group in config["comet_label_binary_groups"]:
    print(group)
' "$SILAC_CONFIG"
)

# Oxidation is a general search modification, not SILAC metadata, so it stays
# defined in the workflow. Group 0 means it is not mutually exclusive with a
# SILAC channel group.
COMET_VARIABLE_MODS=(
  "Oxidation (M)"
  "Deamidated (N)"
  "Deamidated (Q)"
  "Acetyl (Protein N-term)"
  "${COMET_LABEL_MODS[@]}")


COMET_BINARY_MODS=(
  0
  0
  0
  0
  "${COMET_LABEL_BINARY_GROUPS[@]}")

echo "Using SILAC labels: $FFM_LABELS"
echo "Using Comet variable modifications:"
for i in "${!COMET_VARIABLE_MODS[@]}"; do
    echo "  ${COMET_VARIABLE_MODS[$i]}  [binary group ${COMET_BINARY_MODS[$i]}]"
done

# -----------------------------
# Generate experimental design from parsed channels
# -----------------------------
printf "Fraction_Group\tFraction\tSpectra_Filepath\tLabel\tSample\tMSstats_Condition\n" \
  > "$EXPERIMENTAL_DESIGN"

for i in "${!CHANNEL_NAMES[@]}"; do
    LABEL_NUMBER=$((i + 1))
    SAMPLE_NUMBER=$((i + 1))

    printf "1\t1\t%s\t%d\t%d\t%s\n" \
      "$ANALYSIS_MZML" \
      "$LABEL_NUMBER" \
      "$SAMPLE_NUMBER" \
      "${CHANNEL_NAMES[$i]}" \
      >> "$EXPERIMENTAL_DESIGN"
done

#AI
#########################################################################


# -----------------------------
# Create target-decoy database
# -----------------------------
DecoyDatabase \
  -in "$FASTA_DB" \
  -out "$TARGET_DECOY_DB" \
  -decoy_string DECOY_ \
  -decoy_string_position prefix \
  -method reverse

# -----------------------------
# Peptide identification
# -----------------------------
CometAdapter \
  -in "$ANALYSIS_MZML" \
  -database "$TARGET_DECOY_DB" \
  -out "work/${BASENAME}.comet.idXML" \
  -comet_executable /usr/share/OpenMS/THIRDPARTY/Comet/comet.exe \
  -enzyme Trypsin \
  -missed_cleavages 2 \
  -precursor_mass_tolerance 10 \
  -precursor_error_units ppm \
  -fragment_mass_tolerance 0.1 \
  -fragment_error_units Da \
  -instrument high_res \
  -fixed_modifications "Carbamidomethyl (C)" \
  -variable_modifications "${COMET_VARIABLE_MODS[@]}" \
  -binary_modifications "${COMET_BINARY_MODS[@]}" \
  -isotope_error off \
  -threads 0 \
  -force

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

# -----------------------------
# PSM rescoring
# -----------------------------
PercolatorAdapter \
  -in "work/${BASENAME}.comet.indexed.idXML" \
  -out "work/${BASENAME}.percolator.idXML" \
  -use_subprocess true \
  -percolator_executable /usr/share/OpenMS/THIRDPARTY/Percolator/percolator \
  -peptide_level_fdrs \
  -score_type q-value \
  -testFDR 0.01 \
  -trainFDR 0.01 \
  -score:fdr 1.0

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

# -----------------------------
# Resolve SILAC multiplex structure
# -----------------------------
MultiplexResolver \
  -in "work/${BASENAME}.mapped.consensusXML" \
  -in_blacklist "work/${BASENAME}.ffm.blacklist.mzML" \
  -out "work/${BASENAME}.resolved.consensusXML" \
  -out_conflicts "work/${BASENAME}.conflicts.consensusXML" \
  -algorithm:labels "$FFM_LABELS" \
  -algorithm:max_nr_labelled_aas 2 \
  -algorithm:mass_tolerance 0.1 \
  -algorithm:mz_tolerance 10 \
  -algorithm:rt_tolerance 5

IDConflictResolver \
  -in "work/${BASENAME}.resolved.consensusXML" \
  -out "work/${BASENAME}.conflict_resolved.consensusXML" \
  -resolve_method best_score \
  -resolve_between_features highest_intensity

# -----------------------------
# Protein inference and FDR
# -----------------------------
ProteinInference \
  -in "work/${BASENAME}.percolator.fdr01.idXML" \
  -out "work/${BASENAME}.proteins.idXML" \
  -merge_runs all \
  -protein_fdr true \
  -picked_fdr true \
  -picked_decoy_string DECOY_ \
  -picked_decoy_prefix prefix \
  -Algorithm:score_type q-value \
  -Algorithm:score_aggregation_method best \
  -Algorithm:min_peptides_per_protein 2 \
  -Algorithm:annotate_indistinguishable_groups true \
  -Algorithm:greedy_group_resolution \
  -Algorithm:use_shared_peptides true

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
  -fractions:aggregate sum \
  -peptide_out "results/${BASENAME}.peptides.csv" \
  -out "results/${BASENAME}.proteins.csv" \
  -mztab "results/${BASENAME}.mzTab" \
  #-out_qpx "$QPX_DIR"

echo "done"

#!/usr/bin/env bash
set -euo pipefail

#usage:
#bash workflow_single_file_autom_metadata_v2.sh \
#data/mzml/Chris_Ecoli_1-2-4.mzML \
#db/ecoli_k12_uniprot_reviewed.fasta \
#metadata/silac_labels_triplex.tsv

#Input args
if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <input.mzML> <database.fasta> <silac_metadata.tsv>" >&2
    exit 1
fi

INPUT_MZML="$1"
FASTA_DB="$2"
SILAC_METADATA="$3"

#Validate args present and filetypes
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


#Derive names for workflow outputs for dynamic naming
BASENAME="$(basename "$INPUT_MZML")"
BASENAME="${BASENAME%.mzML}"

DB_FILENAME="$(basename "$FASTA_DB")"
DB_BASENAME="${DB_FILENAME%.*}"

#Currently not used, but could be used for QPX output
QPX_DIR="results/qpx/${BASENAME}"

mkdir -p work metadata results "$QPX_DIR"

CENTROIDED_MZML="work/${BASENAME}.centroided.mzML"
TARGET_DECOY_DB="work/${DB_BASENAME}_target_decoy.fasta"
EXPERIMENTAL_DESIGN="metadata/experimental_design_${BASENAME}.tsv"
SILAC_CONFIG="metadata/silac_config_${BASENAME}.json"


#Detect profile vs centroided data w/ FileInfo
#If profile, run PeakPickerHiRes to centroid the data if not skip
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

#print file to be analyzed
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


#Create target-decoy DB w/ decoys marked w/ prefix "DECOY_"
DecoyDatabase \
  -in "$FASTA_DB" \
  -out "$TARGET_DECOY_DB" \
  -decoy_string DECOY_ \
  -decoy_string_position prefix \
  -method reverse

#Peptide identification w/ defaults, but increased fragment mass tolerance to 0.1 Da
#for high-res data as same is done in paper. Variable and binary modifications
#derived from SILAC metadata

#Group 0 means it is not mutually exclusive with a SILAC channel group.
#Non-SILAC variable modifications use binary group 0 and are
#searched with normal variable-modification behavior.

#SILAC medium labels (K4/R6) = binary group 1 and heavy
#labels (K8/R10) = binary group 2. Within each non-zero
#binary group, all label sites are modified together (non-independent).
#Because medium and heavy groups target the same K/R sites,
#both groups cannot be simultaneously applied to a peptide.
#0000 11 22

CometAdapter \
  -in "$ANALYSIS_MZML" \
  -database "$TARGET_DECOY_DB" \
  -out "work/${BASENAME}.comet.idXML" \
  -comet_executable /usr/share/OpenMS/THIRDPARTY/Comet/comet.exe \
  -enzyme Trypsin \
  -missed_cleavages 2 \
  -fragment_mass_tolerance 0.1 \
  -instrument high_res \
  -fixed_modifications "Carbamidomethyl (C)" \
  -variable_modifications "${COMET_VARIABLE_MODS[@]}" \
  -binary_modifications "${COMET_BINARY_MODS[@]}" \
  -reindex false \
  -threads 0 \
  -force

#Peptide indexing as a preparation for Percolator rescoring
#Decoy string and position must match
#done instead of cometadapter's reindexing to avoid issues with Percolator
PeptideIndexer \
  -in "work/${BASENAME}.comet.idXML" \
  -fasta "$TARGET_DECOY_DB" \
  -out "work/${BASENAME}.comet.indexed.idXML" \
  -decoy_string DECOY_ \
  -decoy_string_position prefix

#PSMFeatureExtractor to extract features from the PSMs for Percolator rescoring
PSMFeatureExtractor \
    -in "work/${BASENAME}.comet.indexed.idXML" \
    -out "work/${BASENAME}.comet.features.idXML"

#PSM rescoring for improved identification and FDR control
PercolatorAdapter \
  -in "work/${BASENAME}.comet.features.idXML" \
  -out "work/${BASENAME}.percolator.idXML" \
  -use_subprocess true \
  -percolator_executable /usr/share/OpenMS/THIRDPARTY/Percolator/percolator

#IDFilter to filter PSMs at 1% FDR
IDFilter \
  -in "work/${BASENAME}.percolator.idXML" \
  -out "work/${BASENAME}.percolator.fdr01.idXML" \
  -score:psm 0.01

#SILAC feature detection on MS1 level data to find SILAC pairs/triplets
#default labels are used, but can be modified in the SILAC metadata file
FeatureFinderMultiplex \
  -in "$ANALYSIS_MZML" \
  -out "work/${BASENAME}.ffm.featureXML" \
  -out_multiplets "work/${BASENAME}.ffm.consensusXML" \
  -out_blacklist "work/${BASENAME}.ffm.blacklist.mzML" \
  -algorithm:labels "$FFM_LABELS" \
  -algorithm:max_nr_labelled_aas 2 

#Identification mapping to map PSMs to detected SILAC features
IDMapper \
  -in "work/${BASENAME}.ffm.consensusXML" \
  -id "work/${BASENAME}.percolator.fdr01.idXML" \
  -out "work/${BASENAME}.mapped.consensusXML" \
  -mz_tolerance 10 \
  -mz_reference precursor \
  -consensus:use_subelements \
  -consensus:annotate_ids_with_subelements

#IDConflictResolver to resolve any remaining ambiguous peptide annotations 
#check if resolve between features is needed
IDConflictResolver \
  -in "work/${BASENAME}.mapped.consensusXML" \
  -out "work/${BASENAME}.id_conflict_resolved.consensusXML" \
  -resolve_method best_score \
  -resolve_between_features off


#Resolve SILAC multiplex structure to resolve ambiguous peptide annotations and 
#SILAC multiplex structure since some peptides can be shared between SILAC channels
MultiplexResolver \
  -in "work/${BASENAME}.id_conflict_resolved.consensusXML" \
  -in_blacklist "work/${BASENAME}.ffm.blacklist.mzML" \
  -out "work/${BASENAME}.multiplex_resolved.consensusXML" \
  -out_conflicts "work/${BASENAME}.conflicts.consensusXML" \
  -algorithm:labels "$FFM_LABELS" \
  -algorithm:max_nr_labelled_aas 2

#Protein inference and FDR to infer proteins from the PSMs and control protein-level FDR
#ProteinInference aggregation vs Epifany/Bayesian inference needs to be investigated further
ProteinInference \
  -in "work/${BASENAME}.percolator.fdr01.idXML" \
  -out "work/${BASENAME}.proteins.idXML" \
  -protein_fdr true \
  -picked_decoy_string DECOY_ \
  -picked_decoy_prefix prefix \
  -Algorithm:score_type q-value \
  -Algorithm:min_peptides_per_protein 1 \
  -Algorithm:greedy_group_resolution

#second IDFilter to filter proteins at 1% FDR and remove decoys and unreferenced peptides
IDFilter \
  -in "work/${BASENAME}.proteins.idXML" \
  -out "work/${BASENAME}.protein_groups.idXML" \
  -score:protein 0.01 \
  -remove_decoys \
  -delete_unreferenced_peptide_hits


#Protein quantification + QPX to quantify proteins based on the SILAC multiplex structure
#and generate QPX output (not rn)
ProteinQuantifier \
  -in "work/${BASENAME}.multiplex_resolved.consensusXML" \
  -protein_groups "work/${BASENAME}.protein_groups.idXML" \
  -design "$EXPERIMENTAL_DESIGN" \
  -top:include_all \
  -peptide_out "results/${BASENAME}.peptides.csv" \
  -out "results/${BASENAME}.proteins.csv" \
  -mztab "results/${BASENAME}.mzTab"

#currently removed to avoid issues with QPX output, but can be re-enabled if needed
#-out_qpx "$QPX_DIR"
#-fractions:aggregate sum

echo "done"

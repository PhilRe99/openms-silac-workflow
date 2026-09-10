#!/usr/bin/env bash
set -euo pipefail

#usage:
#bash workflow_single_file_autom_metadata_v2.sh \
#data/mzml/Chris_Ecoli_1-2-4.mzML \
#db/ecoli_k12_uniprot_reviewed.fasta \
#metadata/PXD003327.sdrf.tsv

#Input args
if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <input.mzML> <database.fasta> <metadata.sdrf.tsv>" >&2
    exit 1
fi

INPUT_MZML="$1"
FASTA_DB="$2"
SDRF_METADATA="$3"

#Validate args present and filetypes
if [[ ! -f "$INPUT_MZML" ]]; then
    echo "ERROR: Input mzML not found: $INPUT_MZML" >&2
    exit 1
fi

if [[ ! -f "$FASTA_DB" ]]; then
    echo "ERROR: Input FASTA DB not found: $FASTA_DB" >&2
    exit 1
fi

if [[ ! -f "$SDRF_METADATA" ]]; then
    echo "ERROR: SDRF metadata not found: $SDRF_METADATA" >&2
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

if [[ "$SDRF_METADATA" != *.sdrf.tsv ]]; then
    echo "ERROR: Expected a .sdrf.tsv metadata input: $SDRF_METADATA" >&2
    exit 1
fi

#Derive names for workflow outputs for dynamic naming
RAW_FILENAME="$(basename "$INPUT_MZML")"
RAW_BASENAME="${RAW_FILENAME%.mzML}"

DB_FILENAME="$(basename "$FASTA_DB")"
DB_BASENAME="${DB_FILENAME%.*}"

#optional
METADATA_FILENAME="$(basename "$SDRF_METADATA")"
METADATA_BASENAME="${METADATA_FILENAME%.sdrf.tsv}"

#Currently not used, but could be used for QPX output
QPX_DIR="results/qpx/${RAW_BASENAME}"

mkdir -p work metadata results "$QPX_DIR"

#out experimental design.tsv and openms.tsv
parse_sdrf validate-sdrf   --sdrf_file $SDRF_METADATA   --template ms-proteomics

parse_sdrf convert-openms   -s $SDRF_METADATA

CENTROIDED_MZML="work/${RAW_BASENAME}.centroided.mzML"
TARGET_DECOY_DB="work/${DB_BASENAME}_target_decoy.fasta"
EXPERIMENTAL_DESIGN="experimental_design.tsv"
OPENMS_TSV="openms.tsv"
SILAC_CONFIG="metadata/silac_config_${RAW_BASENAME}.json"

#here comes the extraction of parameters from the openms.tsv file

python3 resolve_silac_config.py \
  "$OPENMS_TSV" \
  "$EXPERIMENTAL_DESIGN" \
  "$INPUT_MZML" \
  "$SILAC_CONFIG"

exit 0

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

DecoyDatabase \
  -in "$FASTA_DB" \
  -out "$TARGET_DECOY_DB" \
  -decoy_string DECOY_ \
  -decoy_string_position prefix \
  -method reverse

CometAdapter \
  -in "$ANALYSIS_MZML" \
  -database "$TARGET_DECOY_DB" \
  -out "work/${RAW_BASENAME}.comet.idXML" \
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

PeptideIndexer \
  -in "work/${RAW_BASENAME}.comet.idXML" \
  -fasta "$TARGET_DECOY_DB" \
  -out "work/${RAW_BASENAME}.comet.indexed.idXML" \
  -decoy_string DECOY_ \
  -decoy_string_position prefix

PSMFeatureExtractor \
    -in "work/${RAW_BASENAME}.comet.indexed.idXML" \
    -out "work/${RAW_BASENAME}.comet.features.idXML"

PercolatorAdapter \
  -in "work/${RAW_BASENAME}.comet.features.idXML" \
  -out "work/${RAW_BASENAME}.percolator.idXML" \
  -use_subprocess true \
  -percolator_executable /usr/share/OpenMS/THIRDPARTY/Percolator/percolator

IDFilter \
  -in "work/${RAW_BASENAME}.percolator.idXML" \
  -out "work/${RAW_BASENAME}.percolator.fdr01.idXML" \
  -score:psm 0.01

FeatureFinderMultiplex \
  -in "$ANALYSIS_MZML" \
  -out "work/${RAW_BASENAME}.ffm.featureXML" \
  -out_multiplets "work/${RAW_BASENAME}.ffm.consensusXML" \
  -out_blacklist "work/${RAW_BASENAME}.ffm.blacklist.mzML" \
  -algorithm:labels "$FFM_LABELS" \
  -algorithm:max_nr_labelled_aas 2 

IDMapper \
  -in "work/${RAW_BASENAME}.ffm.consensusXML" \
  -id "work/${RAW_BASENAME}.percolator.fdr01.idXML" \
  -out "work/${RAW_BASENAME}.mapped.consensusXML" \
  -mz_tolerance 10 \
  -mz_reference precursor \
  -consensus:use_subelements \
  -consensus:annotate_ids_with_subelements

IDConflictResolver \
  -in "work/${RAW_BASENAME}.mapped.consensusXML" \
  -out "work/${RAW_BASENAME}.id_conflict_resolved.consensusXML" \
  -resolve_method best_score \
  -resolve_between_features off

MultiplexResolver \
  -in "work/${RAW_BASENAME}.id_conflict_resolved.consensusXML" \
  -in_blacklist "work/${RAW_BASENAME}.ffm.blacklist.mzML" \
  -out "work/${RAW_BASENAME}.multiplex_resolved.consensusXML" \
  -out_conflicts "work/${RAW_BASENAME}.conflicts.consensusXML" \
  -algorithm:labels "$FFM_LABELS" \
  -algorithm:max_nr_labelled_aas 2

ProteinInference \
  -in "work/${RAW_BASENAME}.percolator.fdr01.idXML" \
  -out "work/${RAW_BASENAME}.proteins.idXML" \
  -protein_fdr true \
  -picked_decoy_string DECOY_ \
  -picked_decoy_prefix prefix \
  -Algorithm:score_type q-value \
  -Algorithm:min_peptides_per_protein 1 \
  -Algorithm:greedy_group_resolution

IDFilter \
  -in "work/${RAW_BASENAME}.proteins.idXML" \
  -out "work/${RAW_BASENAME}.protein_groups.idXML" \
  -score:protein 0.01 \
  -remove_decoys \
  -delete_unreferenced_peptide_hits

ProteinQuantifier \
  -in "work/${RAW_BASENAME}.multiplex_resolved.consensusXML" \
  -protein_groups "work/${RAW_BASENAME}.protein_groups.idXML" \
  -design "$EXPERIMENTAL_DESIGN" \
  -top:include_all \
  -peptide_out "results/${RAW_BASENAME}.peptides.csv" \
  -out "results/${RAW_BASENAME}.proteins.csv" \
  -mztab "results/${RAW_BASENAME}.mzTab"

#currently removed to avoid issues with QPX output, but can be re-enabled if needed
#-out_qpx "$QPX_DIR"
#-fractions:aggregate sum

echo "done"

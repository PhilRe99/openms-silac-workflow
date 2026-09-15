#!/usr/bin/env bash
set -euo pipefail

#usage:
#bash workflow_multifile_sdrf.sh \
#data/mzml/* \
#db/ecoli_k12_uniprot_reviewed.fasta \
#metadata/PXD003327.sdrf.tsv

#Input args
if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <mzML_directory> <database.fasta> <metadata.sdrf.tsv>" >&2
    exit 1
fi

MZML_DIR="$1"
FASTA_DB="$2"
SDRF_METADATA="$3"

#Validate args present and filetypes
if [[ ! -d "$MZML_DIR" ]]; then
    echo "ERROR: mzML directory not found: $MZML_DIR" >&2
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

if [[ "$FASTA_DB" != *.fasta && "$FASTA_DB" != *.fa && "$FASTA_DB" != *.faa ]]; then
    echo "ERROR: Expected a FASTA input (.fasta, .fa, or .faa): $FASTA_DB" >&2
    exit 1
fi

if [[ "$SDRF_METADATA" != *.sdrf.tsv ]]; then
    echo "ERROR: Expected a .sdrf.tsv metadata input: $SDRF_METADATA" >&2
    exit 1
fi

#check for jq dependency
command -v jq >/dev/null 2>&1 || {
    echo "ERROR: jq is required but not installed."
    exit 1
}

#Derive names for workflow outputs for dynamic naming

DB_FILENAME="$(basename "$FASTA_DB")"
DB_BASENAME="${DB_FILENAME%.*}"

#optional
METADATA_FILENAME="$(basename "$SDRF_METADATA")"
METADATA_BASENAME="${METADATA_FILENAME%.sdrf.tsv}"

CENTROIDED_DIR="work/centroided"

#Currently not used, but could be used for QPX output
#QPX_DIR="results/qpx/${RAW_BASENAME}"

mkdir -p work metadata results "$CENTROIDED_DIR"

#out experimental design.tsv and openms.tsv
parse_sdrf validate-sdrf   --sdrf_file "$SDRF_METADATA"   --template ms-proteomics

(
    cd metadata
    parse_sdrf convert-openms -s "$METADATA_FILENAME"
)

#parse_sdrf convert-openms   -s $SDRF_METADATA

TARGET_DECOY_DB="work/${DB_BASENAME}_target_decoy.fasta"
EXPERIMENTAL_DESIGN="metadata/experimental_design.tsv"
QUANTIFICATION_DESIGN="metadata/quantification_design.tsv"
OPENMS_TSV="metadata/openms.tsv"

DecoyDatabase \
  -in "$FASTA_DB" \
  -out "$TARGET_DECOY_DB" \
  -decoy_string DECOY_ \
  -decoy_string_position prefix \
  -method reverse

readarray -t DESIGN_MZMLS < <(
    python3 python_scripts/build_input_file_array.py "$EXPERIMENTAL_DESIGN"
)

INPUT_MZMLS=()
FILTERED_IDS=()
PERCOLATOR_IDS=()
RESOLVED_CONSENSUS=()

for DESIGN_MZML in "${DESIGN_MZMLS[@]}"; do

    RAW_FILENAME="$(basename "$DESIGN_MZML")"
    INPUT_MZML="${MZML_DIR}/${RAW_FILENAME}"

    if [[ ! -f "$INPUT_MZML" ]]; then
        echo "ERROR: mzML from experimental design not found: $INPUT_MZML" >&2
        exit 1
    fi

    INPUT_MZMLS+=("$INPUT_MZML")
done

echo "========== EXPERIMENT FILES =========="
printf '  %s\n' "${INPUT_MZMLS[@]}"
echo "======================================"

for INPUT_MZML in "${INPUT_MZMLS[@]}"; do

    RAW_FILENAME="$(basename "$INPUT_MZML")"
    RAW_BASENAME="${RAW_FILENAME%.mzML}"

    CENTROIDED_MZML="${CENTROIDED_DIR}/${RAW_FILENAME}"
    SILAC_CONFIG="metadata/silac_config_${RAW_BASENAME}.json"

    #echo "Found: $RAW_FILENAME"
    #echo "Found: $RAW_BASENAME"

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

    python3 python_scripts/resolve_silac_config_experiment.py \
    "$OPENMS_TSV" \
    "$EXPERIMENTAL_DESIGN" \
    "$INPUT_MZML" \
    "$SILAC_CONFIG"

    #assigning values directly from json file using jq for easy access
    FIXED_MODIFICATIONS="$(jq -r '.openms_design.FixedModifications' "$SILAC_CONFIG")"
    ENZYME="$(jq -r '.openms_design.Enzyme' "$SILAC_CONFIG")"

    #some of these will be defaults but still added so if they should change in any future run
    #they are correctly assigned
    PRECURSOR_TOLERANCE="$(jq -r '.openms_design.PrecursorMassTolerance' "$SILAC_CONFIG")"
    PRECURSOR_TOLERANCE_UNIT="$(jq -r '.openms_design.PrecursorMassToleranceUnit' "$SILAC_CONFIG")"

    FRAGMENT_TOLERANCE="$(jq -r '.openms_design.FragmentMassTolerance' "$SILAC_CONFIG")"
    FRAGMENT_TOLERANCE_UNIT="$(jq -r '.openms_design.FragmentMassToleranceUnit' "$SILAC_CONFIG")"

    FFM_LABELS="$(jq -r '.ffm_labels' "$SILAC_CONFIG")"

    #mapfile: reads lines of input and stores each line as one element of a Bash array
    #variable_modifications[] prints one element per line
    #-t removes \n
    mapfile -t COMET_VARIABLE_MODS < <(
        jq -r '.variable_modifications[]' "$SILAC_CONFIG"
    )

    mapfile -t COMET_BINARY_MODS < <(
        jq -r '.binary_modifications[]' "$SILAC_CONFIG"
    )

    ##########################################################
    #AI generated
    echo "========== SILAC CONFIG =========="
    echo "Config file:          $SILAC_CONFIG"
    echo "Fixed modifications:  $FIXED_MODIFICATIONS"
    echo "Enzyme:               $ENZYME"
    echo "Precursor tolerance:  $PRECURSOR_TOLERANCE $PRECURSOR_TOLERANCE_UNIT"
    echo "Fragment tolerance:   $FRAGMENT_TOLERANCE $FRAGMENT_TOLERANCE_UNIT"
    echo "FFM labels:            $FFM_LABELS"

    #this sections is to check if variable - binary lineup works

    echo "Variable modifications:"
    for mod in "${COMET_VARIABLE_MODS[@]}"; do
        echo "  $mod"
    done

    echo "Binary modifications:"
    printf '  %s\n' "${COMET_BINARY_MODS[@]}"

    if [[ ${#COMET_VARIABLE_MODS[@]} -ne ${#COMET_BINARY_MODS[@]} ]]; then
        echo "ERROR: Number of variable modifications and binary groups differs." >&2
        exit 1
    fi

    echo "Modification / binary-group mapping:"
    for i in "${!COMET_VARIABLE_MODS[@]}"; do
        echo "  ${COMET_VARIABLE_MODS[$i]} -> ${COMET_BINARY_MODS[$i]}"
    done

    echo "=================================="

    #AI generated
    ###################################################################

    #print file to be analyzed
    echo "Analysis mzML: $ANALYSIS_MZML"


    CometAdapter \
    -in "$ANALYSIS_MZML" \
    -database "$TARGET_DECOY_DB" \
    -out "work/${RAW_BASENAME}.comet.idXML" \
    -comet_executable /usr/share/OpenMS/THIRDPARTY/Comet/comet.exe \
    -enzyme "$ENZYME" \
    -missed_cleavages 2 \
    -fragment_mass_tolerance "$FRAGMENT_TOLERANCE" \
    -fragment_error_units "$FRAGMENT_TOLERANCE_UNIT" \
    -precursor_mass_tolerance "$PRECURSOR_TOLERANCE" \
    -precursor_error_units "$PRECURSOR_TOLERANCE_UNIT" \
    -instrument high_res \
    -fixed_modifications "$FIXED_MODIFICATIONS" \
    -variable_modifications "${COMET_VARIABLE_MODS[@]}" \
    -binary_modifications "${COMET_BINARY_MODS[@]}" \
    -isotope_error 0/1/2/3 \
    -reindex false \
    -threads 0 \
    -force

    PeptideIndexer \
    -in "work/${RAW_BASENAME}.comet.idXML" \
    -fasta "$TARGET_DECOY_DB" \
    -out "work/${RAW_BASENAME}.comet.indexed.idXML" \
    -decoy_string DECOY_ \
    -decoy_string_position prefix

    #optional can also just use flag at indexer
    PSMFeatureExtractor \
        -in "work/${RAW_BASENAME}.comet.indexed.idXML" \
        -out "work/${RAW_BASENAME}.comet.features.idXML"

    PercolatorAdapter \
    -in "work/${RAW_BASENAME}.comet.features.idXML" \
    -out "work/${RAW_BASENAME}.percolator.idXML" \
    -use_subprocess true \
    -percolator_executable /usr/share/OpenMS/THIRDPARTY/Percolator/percolator

    #filtering PSMs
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

    FILTERED_IDS+=(
        "work/${RAW_BASENAME}.percolator.fdr01.idXML"
    )

    PERCOLATOR_IDS+=(
    "work/${RAW_BASENAME}.percolator.idXML"
    )

    RESOLVED_CONSENSUS+=(
        "work/${RAW_BASENAME}.multiplex_resolved.consensusXML"
    )

done

if [[ ${#FILTERED_IDS[@]} -ne ${#INPUT_MZMLS[@]} ]]; then
    echo "ERROR: Number of filtered ID files does not match number of input mzMLs." >&2
    exit 1
fi

if [[ ${#PERCOLATOR_IDS[@]} -ne ${#INPUT_MZMLS[@]} ]]; then
    echo "ERROR: Number of percolater ID files does not match number of input mzMLs." >&2
    exit 1
fi

if [[ ${#RESOLVED_CONSENSUS[@]} -ne ${#INPUT_MZMLS[@]} ]]; then
    echo "ERROR: Number of resolved consensus files does not match number of input mzMLs." >&2
    exit 1
fi

ProteinInference \
    -in "${PERCOLATOR_IDS[@]}" \
    -out "work/experiment.proteins.idXML" \
    -merge_runs all \
    -Merging:allow_disagreeing_settings \
    -protein_fdr true \
    -picked_fdr true \
    -picked_decoy_string DECOY_ \
    -picked_decoy_prefix prefix \
    -Algorithm:score_type q-value \
    -Algorithm:min_peptides_per_protein 1 \
    -Algorithm:greedy_group_resolution

#filtering inferred proteins
IDFilter \
    -in "work/experiment.proteins.idXML" \
    -out "work/experiment.protein_groups.idXML" \
    -score:protein 0.01 \
    -remove_decoys \
    -delete_unreferenced_peptide_hits

FileMerger \
    -in "${RESOLVED_CONSENSUS[@]}" \
    -out "work/experiment.consensusXML" \
    -append_method append_cols

python3 python_scripts/build_quantification_design.py \
    "$EXPERIMENTAL_DESIGN" \
    "$QUANTIFICATION_DESIGN"

ProteinQuantifier \
    -in "work/experiment.consensusXML" \
    -protein_groups "work/experiment.protein_groups.idXML" \
    -design "$QUANTIFICATION_DESIGN" \
    -top:include_all \
    -peptide_out "results/experiment.peptides.csv" \
    -out "results/experiment.proteins.csv" \
    -mztab "results/experiment.mzTab"

#currently removed to avoid issues with QPX output, but can be re-enabled if needed
#-out_qpx "$QPX_DIR"
#-fractions:aggregate sum

echo "done"

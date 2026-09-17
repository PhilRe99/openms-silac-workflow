#!/usr/bin/env bash
set -euo pipefail

# usage:
# bash workflow_multifile_sdrf_raw.sh \
# data/PXD039580/raw \
# db/ecoli_k12_uniprot_reviewed.fasta \
# metadata/PXD039580/PXD039580.sdrf.tsv

# Run from the repository root. Generated files go under
# work/<experiment_id>, metadata/<experiment_id>,
# and results/<experiment_id>. The experiment ID is the SDRF
# filename without .sdrf.tsv. Re-running the same workflow/input reuses its paths.
# The E. coli FASTA above is for a smoke test only; PXD039580 requires a human
# FASTA for meaningful identification and quantification.

#Input args
if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <RAW_directory> <database.fasta> <metadata.sdrf.tsv>" >&2
    exit 1
fi

RAW_DIR="$1"
FASTA_DB="$2"
SDRF_METADATA="$3"

#Validate args present and filetypes
if [[ ! -d "$RAW_DIR" ]]; then
    echo "ERROR: RAW directory not found: $RAW_DIR" >&2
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

# Keep an absolute path because convert-openms runs inside the metadata output directory.
SDRF_METADATA="$(realpath "$SDRF_METADATA")"

#check for jq dependency
command -v jq >/dev/null 2>&1 || {
    echo "ERROR: jq is required but not installed."
    exit 1
}

# Check for ThermoRawFileParser. Different installations expose either the
# .sh wrapper or the self-contained executable.
if command -v ThermoRawFileParser.sh >/dev/null 2>&1; then
    THERMO_RAW_PARSER="ThermoRawFileParser.sh"
elif command -v ThermoRawFileParser >/dev/null 2>&1; then
    THERMO_RAW_PARSER="ThermoRawFileParser"
else
    echo "ERROR: ThermoRawFileParser is required but not installed or not on PATH." >&2
    exit 1
fi

#Derive names for workflow outputs for dynamic naming

DB_FILENAME="$(basename "$FASTA_DB")"
DB_BASENAME="${DB_FILENAME%.*}"

# Derive the output namespace from the SDRF filename.
METADATA_FILENAME="$(basename "$SDRF_METADATA")"
EXPERIMENT_ID="${METADATA_FILENAME%.sdrf.tsv}"

if [[ -z "$EXPERIMENT_ID" || "$EXPERIMENT_ID" == "." || "$EXPERIMENT_ID" == ".." ]]; then
    echo "ERROR: SDRF filename must provide a non-empty experiment ID other than . or .." >&2
    exit 1
fi

WORK_DIR="work/${EXPERIMENT_ID}"
METADATA_DIR="metadata/${EXPERIMENT_ID}/work"
RESULTS_DIR="results/${EXPERIMENT_ID}"

CONVERTED_MZML_DIR="${WORK_DIR}/converted_mzml"
CENTROIDED_DIR="${WORK_DIR}/centroided"

#Currently not used, but could be used for QPX output
#QPX_DIR="${RESULTS_DIR}/qpx/${RAW_BASENAME}"

mkdir -p "$WORK_DIR" "$METADATA_DIR" "$RESULTS_DIR" "$CONVERTED_MZML_DIR" "$CENTROIDED_DIR"

echo "========== EXPERIMENT OUTPUTS =========="
echo "Experiment: $EXPERIMENT_ID"
echo "Metadata:   $METADATA_DIR"
echo "Work:       $WORK_DIR"
echo "Results:    $RESULTS_DIR"

#out experimental design.tsv and openms.tsv
parse_sdrf validate-sdrf   --sdrf_file "$SDRF_METADATA"   --template ms-proteomics

(
    cd "$METADATA_DIR"
    parse_sdrf convert-openms -s "$SDRF_METADATA"
)

#parse_sdrf convert-openms   -s $SDRF_METADATA

TARGET_DECOY_DB="${WORK_DIR}/${DB_BASENAME}_target_decoy.fasta"
EXPERIMENTAL_DESIGN="${METADATA_DIR}/experimental_design.tsv"
QUANTIFICATION_DESIGN="${METADATA_DIR}/quantification_design.tsv"
OPENMS_TSV="${METADATA_DIR}/openms.tsv"

DecoyDatabase \
  -in "$FASTA_DB" \
  -out "$TARGET_DECOY_DB" \
  -decoy_string DECOY_ \
  -decoy_string_position prefix \
  -method reverse

readarray -t DESIGN_RAWS < <(
    python3 python_scripts/build_input_file_array_raw.py "$EXPERIMENTAL_DESIGN"
)

INPUT_RAWS=()
INPUT_MZMLS=()
FILTERED_IDS=()
PERCOLATOR_IDS=()
RESOLVED_CONSENSUS=()

# Resolve every source RAW named by the SDRF-derived design and convert it to
# indexed mzML. The source RAW name remains the metadata identity; the mzML is
# the downstream processing representation.
for DESIGN_RAW in "${DESIGN_RAWS[@]}"; do

    RAW_FILENAME="$(basename "$DESIGN_RAW")"
    INPUT_RAW="${RAW_DIR}/${RAW_FILENAME}"

    if [[ ! -f "$INPUT_RAW" ]]; then
        echo "ERROR: RAW file from experimental design not found: $INPUT_RAW" >&2
        exit 1
    fi

    RAW_BASENAME="${RAW_FILENAME%.*}"
    CONVERTED_MZML="${CONVERTED_MZML_DIR}/${RAW_BASENAME}.mzML"

    echo "========== RAW CONVERSION =========="
    echo "RAW:  $INPUT_RAW"
    echo "mzML: $CONVERTED_MZML"

    if [[ -f "$CONVERTED_MZML" ]]; then
        echo "Converted mzML already exists. Skipping conversion."
    else
        # -f=2: indexed mzML. -p disables Thermo native peak picking so the
        # existing FileInfo/PeakPickerHiRes logic remains responsible for
        # centroiding when the converted spectra are profile data.
        "$THERMO_RAW_PARSER" \
            -i="$INPUT_RAW" \
            -o="$CONVERTED_MZML_DIR" \
            -f=2 \
            -p
    fi

    if [[ ! -f "$CONVERTED_MZML" ]]; then
        echo "ERROR: Expected converted mzML not found: $CONVERTED_MZML" >&2
        exit 1
    fi

    INPUT_RAWS+=("$INPUT_RAW")
    INPUT_MZMLS+=("$CONVERTED_MZML")

done

if [[ ${#INPUT_RAWS[@]} -ne ${#INPUT_MZMLS[@]} ]]; then
    echo "ERROR: Number of RAW files does not match number of converted mzML files." >&2
    exit 1
fi

echo "========== EXPERIMENT FILES =========="
for i in "${!INPUT_RAWS[@]}"; do
    echo "RAW:  ${INPUT_RAWS[$i]}"
    echo "mzML: ${INPUT_MZMLS[$i]}"
    echo
done
echo "======================================"

for i in "${!INPUT_MZMLS[@]}"; do

    INPUT_RAW="${INPUT_RAWS[$i]}"
    INPUT_MZML="${INPUT_MZMLS[$i]}"

    RAW_FILENAME="$(basename "$INPUT_RAW")"
    RAW_BASENAME="${RAW_FILENAME%.*}"
    MZML_FILENAME="$(basename "$INPUT_MZML")"

    CENTROIDED_MZML="${CENTROIDED_DIR}/${MZML_FILENAME}"
    SILAC_CONFIG="${METADATA_DIR}/silac_config_${RAW_BASENAME}.json"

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

    python3 python_scripts/resolve_silac_config_experiment_raw.py \
    "$OPENMS_TSV" \
    "$EXPERIMENTAL_DESIGN" \
    "$INPUT_RAW" \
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
    -out "${WORK_DIR}/${RAW_BASENAME}.comet.idXML" \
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
    -in "${WORK_DIR}/${RAW_BASENAME}.comet.idXML" \
    -fasta "$TARGET_DECOY_DB" \
    -out "${WORK_DIR}/${RAW_BASENAME}.comet.indexed.idXML" \
    -decoy_string DECOY_ \
    -decoy_string_position prefix

    #optional can also just use flag at indexer
    PSMFeatureExtractor \
        -in "${WORK_DIR}/${RAW_BASENAME}.comet.indexed.idXML" \
        -out "${WORK_DIR}/${RAW_BASENAME}.comet.features.idXML"

    PercolatorAdapter \
    -in "${WORK_DIR}/${RAW_BASENAME}.comet.features.idXML" \
    -out "${WORK_DIR}/${RAW_BASENAME}.percolator.idXML" \
    -use_subprocess true \
    -percolator_executable /usr/share/OpenMS/THIRDPARTY/Percolator/percolator

    #filtering PSMs
    IDFilter \
    -in "${WORK_DIR}/${RAW_BASENAME}.percolator.idXML" \
    -out "${WORK_DIR}/${RAW_BASENAME}.percolator.fdr01.idXML" \
    -score:psm 0.01

    FeatureFinderMultiplex \
    -in "$ANALYSIS_MZML" \
    -out "${WORK_DIR}/${RAW_BASENAME}.ffm.featureXML" \
    -out_multiplets "${WORK_DIR}/${RAW_BASENAME}.ffm.consensusXML" \
    -out_blacklist "${WORK_DIR}/${RAW_BASENAME}.ffm.blacklist.mzML" \
    -algorithm:labels "$FFM_LABELS" \
    -algorithm:max_nr_labelled_aas 2

    IDMapper \
    -in "${WORK_DIR}/${RAW_BASENAME}.ffm.consensusXML" \
    -id "${WORK_DIR}/${RAW_BASENAME}.percolator.fdr01.idXML" \
    -out "${WORK_DIR}/${RAW_BASENAME}.mapped.consensusXML" \
    -mz_tolerance 10 \
    -mz_reference precursor \
    -consensus:use_subelements \
    -consensus:annotate_ids_with_subelements

    IDConflictResolver \
    -in "${WORK_DIR}/${RAW_BASENAME}.mapped.consensusXML" \
    -out "${WORK_DIR}/${RAW_BASENAME}.id_conflict_resolved.consensusXML" \
    -resolve_method best_score \
    -resolve_between_features off

    MultiplexResolver \
    -in "${WORK_DIR}/${RAW_BASENAME}.id_conflict_resolved.consensusXML" \
    -in_blacklist "${WORK_DIR}/${RAW_BASENAME}.ffm.blacklist.mzML" \
    -out "${WORK_DIR}/${RAW_BASENAME}.multiplex_resolved.consensusXML" \
    -out_conflicts "${WORK_DIR}/${RAW_BASENAME}.conflicts.consensusXML" \
    -algorithm:labels "$FFM_LABELS" \
    -algorithm:max_nr_labelled_aas 2

    FILTERED_IDS+=(
        "${WORK_DIR}/${RAW_BASENAME}.percolator.fdr01.idXML"
    )

    PERCOLATOR_IDS+=(
    "${WORK_DIR}/${RAW_BASENAME}.percolator.idXML"
    )

    RESOLVED_CONSENSUS+=(
        "${WORK_DIR}/${RAW_BASENAME}.multiplex_resolved.consensusXML"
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
    -out "${WORK_DIR}/experiment.proteins.idXML" \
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
    -in "${WORK_DIR}/experiment.proteins.idXML" \
    -out "${WORK_DIR}/experiment.protein_groups.idXML" \
    -score:protein 0.01 \
    -remove_decoys \
    -delete_unreferenced_peptide_hits

FileMerger \
    -in "${RESOLVED_CONSENSUS[@]}" \
    -out "${WORK_DIR}/experiment.consensusXML" \
    -append_method append_cols


# AI generated description
# ProteinQuantifier requires the Label values in the design to match the
# local channel numbering stored in the consensusXML headers.
#
# The SDRF-derived experimental_design.tsv intentionally uses GLOBAL SILAC
# channel identities (e.g. light=1, medium=2, heavy=3). A light/heavy duplex
# therefore uses labels 1 and 3.
#
# FeatureFinderMultiplex stores only channels present in each run using
# contiguous LOCAL positions. The same duplex is therefore represented as
# light=1, heavy=2.
#
# Keep experimental_design.tsv unchanged as the authoritative experiment
# metadata. Generate a derived ProteinQuantifier-specific view containing
# the local channel numbering required to match the consensusXML.

python3 python_scripts/build_quantification_design_raw.py \
    "$EXPERIMENTAL_DESIGN" \
    "$QUANTIFICATION_DESIGN"

ProteinQuantifier \
    -in "${WORK_DIR}/experiment.consensusXML" \
    -protein_groups "${WORK_DIR}/experiment.protein_groups.idXML" \
    -design "$QUANTIFICATION_DESIGN" \
    -top:include_all \
    -peptide_out "${RESULTS_DIR}/experiment.peptides.csv" \
    -out "${RESULTS_DIR}/experiment.proteins.csv" \
    -mztab "${RESULTS_DIR}/experiment.mzTab"

#currently removed to avoid issues with QPX output, but can be re-enabled if needed
#-out_qpx "$QPX_DIR"
#-fractions:aggregate sum

echo "done"

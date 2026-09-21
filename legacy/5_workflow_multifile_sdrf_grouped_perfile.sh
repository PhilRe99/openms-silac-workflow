#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# SDRF-driven multi-file SILAC workflow -- explicit/manual OpenMS version
#
# Main idea:
#   1) process and rescore every mzML independently
#   2) resolve SILAC multiplets per file
#   3) align/link only files that belong to the same Fraction
#   4) quantify proteins over the resulting fraction-aware consensus map
#
# Compared with the old grouped_v5 workflow, Percolator is ALWAYS per file.
# There is no search-group hashing, IDMerger, IDRipper, or pooled rescoring.
# =============================================================================

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <mzML_directory> <database.fasta> <metadata.sdrf.tsv>" >&2
    exit 1
fi

MZML_DIR="$1"
FASTA_DB="$2"
SDRF_METADATA="$(realpath "$3")"

# Keep the parameters that must stay synchronized in one place.
MISSED_CLEAVAGES="${MISSED_CLEAVAGES:-2}"
PSM_FDR="${PSM_FDR:-0.01}"
PROTEIN_FDR="${PROTEIN_FDR:-0.01}"

for path in "$MZML_DIR" "$FASTA_DB" "$SDRF_METADATA"; do
    [[ -e "$path" ]] || { echo "ERROR: not found: $path" >&2; exit 1; }
done

for cmd in jq python3 parse_sdrf DecoyDatabase FileInfo PeakPickerHiRes \
    CometAdapter PeptideIndexer PSMFeatureExtractor PercolatorAdapter IDFilter \
    FeatureFinderMultiplex IDMapper IDConflictResolver MultiplexResolver \
    ProteinInference MapAlignerIdentification FeatureLinkerUnlabeledQT \
    FileMerger ProteinQuantifier; do
    command -v "$cmd" >/dev/null 2>&1 || { echo "ERROR: missing command: $cmd" >&2; exit 1; }
done

DB_BASENAME="$(basename "$FASTA_DB")"
DB_BASENAME="${DB_BASENAME%.*}"
EXPERIMENT_ID="$(basename "$SDRF_METADATA" .sdrf.tsv)"

WORK_DIR="work/${EXPERIMENT_ID}_manual_perfile"
META_DIR="metadata/${EXPERIMENT_ID}/work_manual_perfile"
RESULTS_DIR="results/${EXPERIMENT_ID}_manual_perfile"
CENTROIDED_DIR="$WORK_DIR/centroided"
LINK_DIR="$WORK_DIR/fraction_linking"
mkdir -p "$WORK_DIR" "$META_DIR" "$RESULTS_DIR" "$CENTROIDED_DIR" "$LINK_DIR"

TARGET_DECOY_DB="$WORK_DIR/${DB_BASENAME}_target_decoy.fasta"
EXPERIMENTAL_DESIGN="$META_DIR/experimental_design.tsv"
OPENMS_TSV="$META_DIR/openms.tsv"
QUANT_DESIGN="$META_DIR/quantification_design.tsv"

# -----------------------------------------------------------------------------
# 1. SDRF -> OpenMS design + target/decoy database
# -----------------------------------------------------------------------------
parse_sdrf validate-sdrf --sdrf_file "$SDRF_METADATA" --template ms-proteomics
(
    cd "$META_DIR"
    parse_sdrf convert-openms -s "$SDRF_METADATA"
)

DecoyDatabase \
    -in "$FASTA_DB" \
    -out "$TARGET_DECOY_DB" \
    -decoy_string DECOY_ \
    -decoy_string_position prefix \
    -method reverse

readarray -t DESIGN_MZMLS < <(
    python3 python_scripts/build_input_file_array.py "$EXPERIMENTAL_DESIGN"
)

FILE_BASES=()
PERCOLATOR_IDS=()
declare -A RESOLVED_BY_BASE=()
declare -A FRACTION_BY_BASE=()

# -----------------------------------------------------------------------------
# 2. Each physical LC-MS run is searched, rescored, and SILAC-resolved by itself
# -----------------------------------------------------------------------------
for DESIGN_MZML in "${DESIGN_MZMLS[@]}"; do
    RAW_FILE="$(basename "$DESIGN_MZML")"
    BASE="${RAW_FILE%.mzML}"
    INPUT_MZML="$MZML_DIR/$RAW_FILE"
    CENTROIDED_MZML="$CENTROIDED_DIR/$RAW_FILE"
    CONFIG="$META_DIR/silac_config_${BASE}.json"

    [[ -f "$INPUT_MZML" ]] || { echo "ERROR: missing mzML: $INPUT_MZML" >&2; exit 1; }
    FILE_BASES+=("$BASE")

    echo
    echo "========== $RAW_FILE =========="

    FILEINFO="$(FileInfo -in "$INPUT_MZML")"
    if grep -q "Profile (Profile)" <<< "$FILEINFO"; then
        PeakPickerHiRes -in "$INPUT_MZML" -out "$CENTROIDED_MZML"
        ANALYSIS_MZML="$CENTROIDED_MZML"
    elif grep -q "Centroid (Centroid)" <<< "$FILEINFO"; then
        ANALYSIS_MZML="$INPUT_MZML"
    else
        echo "ERROR: could not determine spectrum type: $INPUT_MZML" >&2
        exit 1
    fi

    python3 python_scripts/resolve_silac_config_experiment.py \
        "$OPENMS_TSV" "$EXPERIMENTAL_DESIGN" "$INPUT_MZML" "$CONFIG" "$ANALYSIS_MZML"

    FIXED_MODS="$(jq -r '.openms_design.FixedModifications' "$CONFIG")"
    ENZYME="$(jq -r '.openms_design.Enzyme' "$CONFIG")"
    PRECURSOR_TOL="$(jq -r '.openms_design.PrecursorMassTolerance' "$CONFIG")"
    PRECURSOR_UNIT="$(jq -r '.openms_design.PrecursorMassToleranceUnit' "$CONFIG")"
    FRAGMENT_TOL="$(jq -r '.openms_design.FragmentMassTolerance' "$CONFIG")"
    FRAGMENT_UNIT="$(jq -r '.openms_design.FragmentMassToleranceUnit' "$CONFIG")"
    LABELS="$(jq -r '.ffm_labels' "$CONFIG")"
    mapfile -t VAR_MODS < <(jq -r '.variable_modifications[]' "$CONFIG")
    mapfile -t BIN_MODS < <(jq -r '.binary_modifications[]' "$CONFIG")

    [[ ${#VAR_MODS[@]} -eq ${#BIN_MODS[@]} ]] || {
        echo "ERROR: variable/binary modification counts differ for $RAW_FILE" >&2
        exit 1
    }

    echo "labels:              $LABELS"
    echo "precursor tolerance: $PRECURSOR_TOL $PRECURSOR_UNIT"
    echo "fragment tolerance:  $FRAGMENT_TOL $FRAGMENT_UNIT"

    COMET_ID="$WORK_DIR/$BASE.comet.idXML"
    INDEXED_ID="$WORK_DIR/$BASE.comet.indexed.idXML"
    FEATURES_ID="$WORK_DIR/$BASE.comet.features.idXML"
    PERCOLATOR_ID="$WORK_DIR/$BASE.percolator.idXML"
    FILTERED_ID="$WORK_DIR/$BASE.percolator.fdr01.idXML"

    CometAdapter \
        -in "$ANALYSIS_MZML" \
        -database "$TARGET_DECOY_DB" \
        -out "$COMET_ID" \
        -comet_executable /usr/share/OpenMS/THIRDPARTY/Comet/comet.exe \
        -enzyme "$ENZYME" \
        -missed_cleavages "$MISSED_CLEAVAGES" \
        -fragment_mass_tolerance "$FRAGMENT_TOL" \
        -fragment_error_units "$FRAGMENT_UNIT" \
        -precursor_mass_tolerance "$PRECURSOR_TOL" \
        -precursor_error_units "$PRECURSOR_UNIT" \
        -instrument high_res \
        -fixed_modifications "$FIXED_MODS" \
        -variable_modifications "${VAR_MODS[@]}" \
        -binary_modifications "${BIN_MODS[@]}" \
        -isotope_error 0/1/2/3 \
        -reindex false \
        -threads 0 \
        -force

    PeptideIndexer \
        -in "$COMET_ID" \
        -fasta "$TARGET_DECOY_DB" \
        -out "$INDEXED_ID" \
        -decoy_string DECOY_ \
        -decoy_string_position prefix

    PSMFeatureExtractor -in "$INDEXED_ID" -out "$FEATURES_ID"

    # Per-file Percolator: no IDMerger/IDRipper and no cross-run FDR population.
    PercolatorAdapter \
        -in "$FEATURES_ID" \
        -out "$PERCOLATOR_ID" \
        -use_subprocess true \
        -percolator_executable /usr/share/OpenMS/THIRDPARTY/Percolator/percolator \
        -score_type q-value

    IDFilter -in "$PERCOLATOR_ID" -out "$FILTERED_ID" -score:psm "$PSM_FDR"

    FFM="$WORK_DIR/$BASE.ffm.consensusXML"
    BLACKLIST="$WORK_DIR/$BASE.ffm.blacklist.mzML"
    MAPPED="$WORK_DIR/$BASE.mapped.consensusXML"
    CONFLICT_RESOLVED="$WORK_DIR/$BASE.id_conflict_resolved.consensusXML"
    RESOLVED="$WORK_DIR/$BASE.multiplex_resolved.consensusXML"

    FeatureFinderMultiplex \
        -in "$ANALYSIS_MZML" \
        -out_multiplets "$FFM" \
        -out_blacklist "$BLACKLIST" \
        -algorithm:labels "$LABELS" \
        -algorithm:max_nr_labelled_aas "$MISSED_CLEAVAGES"

    IDMapper \
        -in "$FFM" \
        -id "$FILTERED_ID" \
        -out "$MAPPED" \
        -mz_tolerance 10 \
        -mz_reference precursor \
        -consensus:use_subelements \
        -consensus:annotate_ids_with_subelements

    IDConflictResolver \
        -in "$MAPPED" \
        -out "$CONFLICT_RESOLVED" \
        -resolve_method best_score \
        -resolve_between_features off

    MultiplexResolver \
        -in "$CONFLICT_RESOLVED" \
        -in_blacklist "$BLACKLIST" \
        -out "$RESOLVED" \
        -algorithm:labels "$LABELS" \
        -algorithm:max_nr_labelled_aas "$MISSED_CLEAVAGES"

    PERCOLATOR_IDS+=("$PERCOLATOR_ID")
    RESOLVED_BY_BASE["$BASE"]="$RESOLVED"
done

# -----------------------------------------------------------------------------
# 3. Protein inference across the experiment
# -----------------------------------------------------------------------------
ProteinInference \
    -in "${PERCOLATOR_IDS[@]}" \
    -out "$WORK_DIR/experiment.proteins.idXML" \
    -merge_runs all \
    -Merging:allow_disagreeing_settings \
    -protein_fdr true \
    -picked_fdr true \
    -picked_decoy_string DECOY_ \
    -picked_decoy_prefix prefix \
    -Algorithm:score_type q-value \
    -Algorithm:min_peptides_per_protein 1 \
    -Algorithm:greedy_group_resolution

IDFilter \
    -in "$WORK_DIR/experiment.proteins.idXML" \
    -out "$WORK_DIR/experiment.protein_groups.idXML" \
    -score:protein "$PROTEIN_FDR" \
    -remove_decoys \
    -delete_unreferenced_peptide_hits

# -----------------------------------------------------------------------------
# 4. Align/link only runs with the same Fraction, then combine fractions
# -----------------------------------------------------------------------------
UNIQUE_FRACTIONS=()
declare -A SEEN_FRACTION=()

while IFS=$'\t' read -r FRACTION BASE; do
    FRACTION_BY_BASE["$BASE"]="$FRACTION"
    if [[ -z "${SEEN_FRACTION[$FRACTION]+x}" ]]; then
        UNIQUE_FRACTIONS+=("$FRACTION")
        SEEN_FRACTION["$FRACTION"]=1
    fi
done < <(
    python3 - "$EXPERIMENTAL_DESIGN" <<'PY'
import csv, os, sys
lines=[]
with open(sys.argv[1]) as fh:
    for line in fh:
        if not line.strip():
            break
        lines.append(line)
reader=csv.DictReader(lines, delimiter='\t')
seen=set()
for row in reader:
    key=(row['Fraction'], os.path.splitext(os.path.basename(row['Spectra_Filepath']))[0])
    if key not in seen:
        seen.add(key)
        print(*key, sep='\t')
PY
)

LINKED_FRACTIONS=()
for FRACTION in "${UNIQUE_FRACTIONS[@]}"; do
    INPUTS=()
    BASES=()
    for BASE in "${FILE_BASES[@]}"; do
        if [[ "${FRACTION_BY_BASE[$BASE]:-}" == "$FRACTION" ]]; then
            BASES+=("$BASE")
            INPUTS+=("${RESOLVED_BY_BASE[$BASE]}")
        fi
    done

    SAFE_FRACTION="$(printf '%s' "$FRACTION" | sed 's/[^A-Za-z0-9._-]/_/g')"
    LINKED="$LINK_DIR/fraction_${SAFE_FRACTION}.linked.consensusXML"

    echo
    echo "========== LINK FRACTION $FRACTION =========="
    printf '  %s\n' "${INPUTS[@]}"

    if [[ ${#INPUTS[@]} -eq 1 ]]; then
        cp "${INPUTS[0]}" "$LINKED"
    else
        ALIGNED=()
        for BASE in "${BASES[@]}"; do
            ALIGNED+=("$LINK_DIR/fraction_${SAFE_FRACTION}.${BASE}.aligned.consensusXML")
        done

        MapAlignerIdentification -in "${INPUTS[@]}" -out "${ALIGNED[@]}"

        RAW_LINKED="$LINK_DIR/fraction_${SAFE_FRACTION}.linked.raw.consensusXML"
        FeatureLinkerUnlabeledQT -in "${ALIGNED[@]}" -out "$RAW_LINKED" -keep_subelements

        IDConflictResolver \
            -in "$RAW_LINKED" \
            -out "$LINKED" \
            -resolve_method best_score \
            -resolve_between_features off
    fi

    LINKED_FRACTIONS+=("$LINKED")
done

EXPERIMENT_CONSENSUS="$WORK_DIR/experiment.consensusXML"
if [[ ${#LINKED_FRACTIONS[@]} -eq 1 ]]; then
    cp "${LINKED_FRACTIONS[0]}" "$EXPERIMENT_CONSENSUS"
else
    FileMerger \
        -in "${LINKED_FRACTIONS[@]}" \
        -out "$EXPERIMENT_CONSENSUS" \
        -append_method append_cols \
        -annotate_file_origin
fi

# ProteinQuantifier needs local contiguous channel numbers (e.g. duplex 1/2,
# not global light/heavy 1/3), so keep using the existing small adapter helper.
python3 python_scripts/build_quantification_design.py \
    "$EXPERIMENTAL_DESIGN" "$QUANT_DESIGN"

ProteinQuantifier \
    -in "$EXPERIMENT_CONSENSUS" \
    -protein_groups "$WORK_DIR/experiment.protein_groups.idXML" \
    -design "$QUANT_DESIGN" \
    -fractions:aggregate sum \
    -top:include_all \
    -peptide_out "$RESULTS_DIR/experiment.peptides.csv" \
    -out "$RESULTS_DIR/experiment.proteins.csv" \
    -mztab "$RESULTS_DIR/experiment.mzTab"

echo
echo "========== COMPLETE =========="
echo "results: $RESULTS_DIR"
echo "================================"

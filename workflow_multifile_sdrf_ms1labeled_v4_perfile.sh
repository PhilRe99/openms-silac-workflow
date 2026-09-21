#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# SDRF-driven multi-file SILAC workflow -- MS1LabeledWorkflow version
#
# Main idea:
#   1) search + Percolator independently for every physical mzML
#   2) group only by the physical SILAC plex required by MS1LabeledWorkflow
#   3) let MS1LabeledWorkflow do feature detection, label-state handling,
#      alignment/linking, protein inference, ratios, mzTab and QPX export
#
# No pooled Percolator, search hashes, IDMerger, IDRipper, or manual linker chain.
# =============================================================================

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <mzML_directory> <database.fasta> <metadata.sdrf.tsv>" >&2
    exit 1
fi

MZML_DIR="$1"
FASTA_DB="$2"
SDRF_METADATA="$(realpath "$3")"

# Parameters that need to remain consistent across upstream search and MS1 labels.
MISSED_CLEAVAGES="${MISSED_CLEAVAGES:-2}"
PSM_FDR="${PSM_FDR:-0.01}"
PROTEIN_FDR="${PROTEIN_FDR:-0.01}"

for path in "$MZML_DIR" "$FASTA_DB" "$SDRF_METADATA"; do
    [[ -e "$path" ]] || { echo "ERROR: not found: $path" >&2; exit 1; }
done

for cmd in jq python3 parse_sdrf DecoyDatabase FileInfo PeakPickerHiRes \
    CometAdapter PeptideIndexer PSMFeatureExtractor PercolatorAdapter MS1LabeledWorkflow; do
    command -v "$cmd" >/dev/null 2>&1 || { echo "ERROR: missing command: $cmd" >&2; exit 1; }
done

DB_BASENAME="$(basename "$FASTA_DB")"
DB_BASENAME="${DB_BASENAME%.*}"
EXPERIMENT_ID="$(basename "$SDRF_METADATA" .sdrf.tsv)"

WORK_DIR="work/${EXPERIMENT_ID}_ms1labeled_perfile"
META_DIR="metadata/${EXPERIMENT_ID}/work_ms1labeled_perfile"
RESULTS_DIR="results/${EXPERIMENT_ID}_ms1labeled_perfile"
CENTROIDED_DIR="$WORK_DIR/centroided"
mkdir -p "$WORK_DIR" "$META_DIR" "$RESULTS_DIR" "$CENTROIDED_DIR"

TARGET_DECOY_DB="$WORK_DIR/${DB_BASENAME}_target_decoy.fasta"
EXPERIMENTAL_DESIGN="$META_DIR/experimental_design.tsv"
OPENMS_TSV="$META_DIR/openms.tsv"
FILE_STATE="$META_DIR/files.tsv"
GROUPS_TSV="$META_DIR/ms1_groups.tsv"
MEMBERS_TSV="$META_DIR/ms1_group_members.tsv"
MAPPING_TSV="$META_DIR/ms1_design_mapping.tsv"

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

printf 'base\tmzml\tidxml\tconfig\tlabels\n' > "$FILE_STATE"

# -----------------------------------------------------------------------------
# 2. Search and Percolator are completely independent per mzML
# -----------------------------------------------------------------------------
for DESIGN_MZML in "${DESIGN_MZMLS[@]}"; do
    RAW_FILE="$(basename "$DESIGN_MZML")"
    BASE="${RAW_FILE%.mzML}"
    INPUT_MZML="$MZML_DIR/$RAW_FILE"
    CENTROIDED_MZML="$CENTROIDED_DIR/$RAW_FILE"
    CONFIG="$META_DIR/silac_config_${BASE}.json"

    [[ -f "$INPUT_MZML" ]] || { echo "ERROR: missing mzML: $INPUT_MZML" >&2; exit 1; }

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
    PERCOLATOR_ID="$WORK_DIR/$BASE.percolator.pep.fdr01.idXML"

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

    # MS1LabeledWorkflow wants PEP as the main score and already-filtered PSMs.
    # train/test FDR are deliberately left at Percolator's defaults; PSM_FDR is
    # the final per-file q-value cutoff applied to the exported IDs.
    PercolatorAdapter \
        -in "$FEATURES_ID" \
        -out "$PERCOLATOR_ID" \
        -use_subprocess true \
        -percolator_executable /usr/share/OpenMS/THIRDPARTY/Percolator/percolator \
        -score_type pep \
        -score:fdr "$PSM_FDR"

    printf '%s\t%s\t%s\t%s\t%s\n' \
        "$BASE" "$ANALYSIS_MZML" "$PERCOLATOR_ID" "$CONFIG" "$LABELS" >> "$FILE_STATE"
done

# -----------------------------------------------------------------------------
# 3. Build one MS1LabeledWorkflow design per physical plex
#
# One invocation has one fixed -labels scheme.  A duplex and triplex therefore
# remain separate.  This block only adapts identifiers for the local call:
#   global Label -> local channel position
#   original Fraction_Group -> consecutive local Fraction_Group
# It also writes the mapping explicitly for provenance.
# -----------------------------------------------------------------------------
python3 - "$EXPERIMENTAL_DESIGN" "$FILE_STATE" "$META_DIR" \
    "$GROUPS_TSV" "$MEMBERS_TSV" "$MAPPING_TSV" <<'PY'
import csv, hashlib, json, os, re, sys
from collections import defaultdict

src_design, state_path, out_root, groups_path, members_path, mapping_path = sys.argv[1:]

# OpenMS designs contain a file table and a sample table separated by a blank line.
with open(src_design, newline='') as fh:
    lines = list(fh)
sep = next((i for i, line in enumerate(lines) if not line.strip()), None)
if sep is None:
    raise SystemExit('ERROR: experimental_design.tsv has no table separator')
file_reader = csv.DictReader(lines[:sep], delimiter='\t')
sample_reader = csv.DictReader(lines[sep+1:], delimiter='\t')
file_rows = list(file_reader)
sample_rows = list(sample_reader)

with open(state_path, newline='') as fh:
    states = list(csv.DictReader(fh, delimiter='\t'))
state_by_base = {row['base']: row for row in states}

# Exact label chemistry defines one MS1LabeledWorkflow call.
by_labels = defaultdict(list)
for row in states:
    by_labels[row['labels']].append(row)

def channel_count(labels):
    return len(re.findall(r'\[[^\]]*\]', labels))

def group_name(labels):
    n = channel_count(labels)
    prefix = {2:'duplex', 3:'triplex', 4:'quadruplex'}.get(n, f'plex{n}')
    return f"{prefix}_{hashlib.sha256(labels.encode()).hexdigest()[:8]}"

group_by_base = {}
for labels, rows in by_labels.items():
    g = group_name(labels)
    for row in rows:
        group_by_base[row['base']] = g

# Never split one original Fraction_Group over different physical plexes.
fg_to_groups = defaultdict(set)
for row in file_rows:
    base = os.path.splitext(os.path.basename(row['Spectra_Filepath']))[0]
    if base in group_by_base:
        fg_to_groups[row['Fraction_Group']].add(group_by_base[base])
bad = {fg: groups for fg, groups in fg_to_groups.items() if len(groups) > 1}
if bad:
    raise SystemExit('ERROR: one Fraction_Group spans multiple SILAC plexes: ' + str(bad))

with open(groups_path, 'w', newline='') as gf, \
     open(members_path, 'w', newline='') as mf, \
     open(mapping_path, 'w', newline='') as pf:

    gw = csv.writer(gf, delimiter='\t', lineterminator='\n')
    mw = csv.writer(mf, delimiter='\t', lineterminator='\n')
    pw = csv.writer(pf, delimiter='\t', lineterminator='\n')
    gw.writerow(['group','labels','design'])
    mw.writerow(['group','mzml','idxml'])
    pw.writerow(['group','file','original_label','local_label',
                 'original_fraction_group','local_fraction_group'])

    for labels, group_states in by_labels.items():
        group = group_name(labels)
        group_dir = os.path.join(out_root, group)
        os.makedirs(group_dir, exist_ok=True)
        design_out = os.path.join(group_dir, 'experimental_design.tsv')

        analysis_by_base = {row['base']: row['mzml'] for row in group_states}
        label_map_by_base = {}
        for state in group_states:
            with open(state['config']) as fh:
                cfg = json.load(fh)
            global_labels = [str(x) for x in cfg['labels']]
            label_map_by_base[state['base']] = {
                old: str(i) for i, old in enumerate(global_labels, start=1)
            }

        selected=[]
        for original in file_rows:
            base = os.path.splitext(os.path.basename(original['Spectra_Filepath']))[0]
            if base not in analysis_by_base:
                continue
            row = dict(original)
            mapping = label_map_by_base[base]
            if row['Label'] not in mapping:
                raise SystemExit(f"ERROR: {base} label {row['Label']} missing from SILAC config")
            row['_original_label'] = row['Label']
            row['_original_fg'] = row['Fraction_Group']
            row['Label'] = mapping[row['Label']]
            row['Spectra_Filepath'] = analysis_by_base[base]
            selected.append(row)

        original_fgs = sorted({r['Fraction_Group'] for r in selected}, key=lambda x: int(x))
        fg_map = {old: str(i) for i, old in enumerate(original_fgs, start=1)}
        for row in selected:
            old_fg = row['Fraction_Group']
            row['Fraction_Group'] = fg_map[old_fg]
            base = os.path.splitext(os.path.basename(row['Spectra_Filepath']))[0]
            pw.writerow([group, base, row['_original_label'], row['Label'],
                         row['_original_fg'], row['Fraction_Group']])

        expected = {str(i) for i in range(1, channel_count(labels)+1)}
        for state in group_states:
            observed = {r['Label'] for r in selected
                        if os.path.splitext(os.path.basename(r['Spectra_Filepath']))[0] == state['base']}
            if observed != expected:
                raise SystemExit(f"ERROR: {state['base']} has labels {sorted(observed)}, expected {sorted(expected)}")

        used_samples = {r['Sample'] for r in selected}
        with open(design_out, 'w', newline='') as out:
            fw = csv.DictWriter(out, fieldnames=file_reader.fieldnames,
                                delimiter='\t', lineterminator='\n')
            fw.writeheader()
            for row in selected:
                fw.writerow({k: row[k] for k in file_reader.fieldnames})
            out.write('\n')
            sw = csv.DictWriter(out, fieldnames=sample_reader.fieldnames,
                                delimiter='\t', lineterminator='\n')
            sw.writeheader()
            for row in sample_rows:
                if row.get('Sample') in used_samples:
                    sw.writerow(row)

        gw.writerow([group, labels, design_out])
        for state in group_states:
            mw.writerow([group, state['mzml'], state['idxml']])
PY

# -----------------------------------------------------------------------------
# 4. One high-level OpenMS call per physical SILAC plex
# -----------------------------------------------------------------------------
while IFS=$'\t' read -r GROUP LABELS GROUP_DESIGN; do
    [[ "$GROUP" == "group" ]] && continue

    GROUP_MZMLS=()
    GROUP_IDS=()
    while IFS=$'\t' read -r MEMBER_GROUP MZML IDXML; do
        [[ "$MEMBER_GROUP" == "$GROUP" ]] || continue
        GROUP_MZMLS+=("$MZML")
        GROUP_IDS+=("$IDXML")
    done < "$MEMBERS_TSV"

    GROUP_RESULTS="$RESULTS_DIR/$GROUP"
    mkdir -p "$GROUP_RESULTS"

    echo
    echo "========== MS1LabeledWorkflow: $GROUP =========="
    echo "labels: $LABELS"
    printf '  %s\n' "${GROUP_MZMLS[@]}"

    MS1LabeledWorkflow \
        -in "${GROUP_MZMLS[@]}" \
        -ids "${GROUP_IDS[@]}" \
        -design "$GROUP_DESIGN" \
        -fasta "$TARGET_DECOY_DB" \
        -labels "$LABELS" \
        -max_nr_labelled_aas "$MISSED_CLEAVAGES" \
        -proteinFDR "$PROTEIN_FDR" \
        -picked_proteinFDR true \
        -ProteinQuantification:fractions:aggregate sum \
        -ratios:reference_channel 1 \
        -ratios:min_ratio_count 2 \
        -ratios:normalize true \
        -out "$GROUP_RESULTS/experiment.mzTab" \
        -out_cxml "$GROUP_RESULTS/experiment.consensusXML" \
        -out_qpx "$GROUP_RESULTS/qpx" \
        -threads 0

done < "$GROUPS_TSV"

echo
echo "========== COMPLETE =========="
echo "results:       $RESULTS_DIR"
echo "group mapping: $MAPPING_TSV"
echo "================================"

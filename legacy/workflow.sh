#!/usr/bin/env bash
# =============================================================================
#  Full SILAC workflow in OpenMS
#
#  Skeleton / pseudocode: every tool name and parameter below was checked
#  against src/topp/ in this checkout, but the file names, tolerances and
#  design are placeholders -- adapt them to your data before running.
#
#  Inputs : Thermo .raw files, protein FASTA, SILAC label spec
#  Layout : RUNS x FRACTIONS, raw file named  <run>_f<fraction>.raw
#  Outputs: proteins.csv, peptides.csv, result.mzTab, qpx_out/*.parquet
# =============================================================================
set -euo pipefail

RUNS=( A B C )            # one fraction group per biological sample / replicate
FRACTIONS=( 1 2 3 )       # offline fractions per run; use ( 1 ) if unfractionated
FASTA=human.fasta

# Label spec, exactly as FeatureFinderMultiplex / MultiplexResolver expect it:
#   "[][Lys8,Arg10]"              duplex  (light / heavy)
#   "[][Lys4,Arg6][Lys8,Arg10]"   triplex (light / medium / heavy)
LABELS="[][Lys8,Arg10]"

# Max labelled amino acids per peptide minus one; for tryptic SILAC this is the
# max number of missed cleavages.
MAX_LABELLED_AAS=1

# -----------------------------------------------------------------------------
#  Experimental design: one row per (file, channel).
#  Every fraction of one run shares a Fraction_Group. Label 1 = light, 2 = heavy
#  (in a triplex: 1 = light, 2 = medium, 3 = heavy).
#  Spectra_Filepath MUST match the mzML names that end up in the consensusXML
#  column headers, or ProteinQuantifier cannot resolve columns to assays.
# -----------------------------------------------------------------------------
DESIGN=experimental_design.tsv
cat > "$DESIGN" <<'EOF'
Fraction_Group	Fraction	Spectra_Filepath	Label	Sample	MSstats_Condition
1	1	A_f1.mzML	1	1	control
1	1	A_f1.mzML	2	2	treated
1	2	A_f2.mzML	1	1	control
1	2	A_f2.mzML	2	2	treated
1	3	A_f3.mzML	1	1	control
1	3	A_f3.mzML	2	2	treated
2	1	B_f1.mzML	1	3	control
2	1	B_f1.mzML	2	4	treated
2	2	B_f2.mzML	1	3	control
2	2	B_f2.mzML	2	4	treated
2	3	B_f3.mzML	1	3	control
2	3	B_f3.mzML	2	4	treated
3	1	C_f1.mzML	1	5	control
3	1	C_f1.mzML	2	6	treated
3	2	C_f2.mzML	1	5	control
3	2	C_f2.mzML	2	6	treated
3	3	C_f3.mzML	1	5	control
3	3	C_f3.mzML	2	6	treated
EOF

# =============================================================================
#  0. Target-decoy database
# =============================================================================
DecoyDatabase -in "$FASTA" -out db_td.fasta -decoy_string DECOY_ -method reverse

# =============================================================================
#  1-2a. Per (run, fraction): raw conversion + MS2 search
# =============================================================================
ALL_ID=()
for r in "${RUNS[@]}"; do
 for f in "${FRACTIONS[@]}"; do
  b="${r}_f${f}"

  # --- 1. conversion (ThermoRawFileParser under the hood) --------------------
  FileConverter -in "$b.raw" -out "$b.mzML" \
                -RawToMzML:ThermoRaw_executable ThermoRawFileParser.exe
  # If the run is in profile mode, pick peaks first:
  #   PeakPickerHiRes -in "$b.mzML" -out "$b.mzML"

  # --- 2a. identification ----------------------------------------------------
  # The SILAC labels MUST be variable modifications here, otherwise the heavy
  # channel's MS2 spectra stay unidentified and MultiplexResolver will push half
  # the multiplets into -out_conflicts.
  #   Lys8  = Label:13C(6)15N(2) (K)      Arg10 = Label:13C(6)15N(4) (R)
  # For a triplex also add: "Label:2H(4) (K)" (Lys4) and "Label:13C(6) (R)" (Arg6)
  #
  # CometAdapter stamps 'extra_features' (the Percolator feature set) itself, so
  # no PSMFeatureExtractor step is needed before PercolatorAdapter.
  CometAdapter -in "$b.mzML" -database db_td.fasta -out "$b.idXML" \
      -enzyme Trypsin \
      -missed_cleavages "$MAX_LABELLED_AAS" \
      -precursor_mass_tolerance 10 \
      -precursor_error_units ppm \
      -fixed_modifications "Carbamidomethyl (C)" \
      -variable_modifications "Oxidation (M)" "Label:13C(6)15N(2) (K)" "Label:13C(6)15N(4) (R)"

  # target/decoy association -- Percolator cannot train without it
  PeptideIndexer -in "$b.idXML" -fasta db_td.fasta -out "$b.idx.idXML"
  ALL_ID+=( "$b.idx.idXML" )
 done
done

# =============================================================================
#  2b. Percolator rescoring -- ONCE over every run and fraction
#      Pooling gives the SVM far more PSMs than a single file offers and puts
#      every run on one score scale. -score_type pep because ProteinInference
#      (step 7) aggregates posterior error probabilities.
# =============================================================================
PercolatorAdapter \
    -in "${ALL_ID[@]}" \
    -out all.perc.idXML \
    -percolator_executable percolator \
    -enzyme trypsin \
    -score_type pep \
    -peptide_level_fdrs \
    -post_processing_tdc \
    -out_pin all.pin

# split the merged result back into one idXML per input file (uses 'file_origin')
IDRipper -in all.perc.idXML -out ./perc_split/

# =============================================================================
#  3-5. Per (run, fraction): multiplex feature detection, ID mapping, resolving
# =============================================================================
for r in "${RUNS[@]}"; do
 for f in "${FRACTIONS[@]}"; do
  b="${r}_f${f}"

  IDFilter -in "perc_split/$b.idXML" -out "$b.filt.idXML" -score:psm 0.01

  # --- 3. MS1 multiplex feature detection ------------------------------------
  # -out_multiplets is the main output (the doublets/triplets).
  # -out_blacklist is consumed by MultiplexResolver to rebuild knocked-out partners.
  FeatureFinderMultiplex \
      -in "$b.mzML" \
      -out "$b.features.featureXML" \
      -out_multiplets "$b.multiplets.consensusXML" \
      -out_blacklist "$b.blacklist.mzML" \
      -algorithm:labels "$LABELS" \
      -algorithm:charge 1:4 \
      -algorithm:max_nr_labelled_aas "$MAX_LABELLED_AAS" \
      -algorithm:mz_tolerance 6 \
      -algorithm:mz_unit ppm
  # -algorithm:knock_out is a FLAG: add it bare (no value) if channels can be
  # entirely absent. Passing "false" is a command-line error.

  # --- 4. map identifications onto the multiplets -----------------------------
  IDMapper \
      -id "$b.filt.idXML" \
      -in "$b.multiplets.consensusXML" \
      -out "$b.mapped.consensusXML" \
      -rt_tolerance 5 \
      -mz_tolerance 10 \
      -mz_measure ppm

  # --- 5. resolve quant/ID conflicts per multiplet ----------------------------
  # Checks the observed mass shifts against the sequence's K/R content and fills
  # in missing partners from the blacklisted peaks.
  MultiplexResolver \
      -in "$b.mapped.consensusXML" \
      -in_blacklist "$b.blacklist.mzML" \
      -out "$b.resolved.consensusXML" \
      -out_conflicts "$b.conflicts.consensusXML" \
      -algorithm:labels "$LABELS" \
      -algorithm:max_nr_labelled_aas "$MAX_LABELLED_AAS"

  # One peptide ID per consensus feature. REQUIRED for the QPX export in step 8:
  # duplicate (peptidoform, charge, run, scan) keys are refused outright.
  IDConflictResolver -in "$b.resolved.consensusXML" -out "$b.clean.consensusXML"
 done
done

# =============================================================================
#  6. Link -- ONE FRACTION AT A TIME
#     FeatureLinker refuses -design with consensusXML input
#     (src/topp/FeatureLinkerBase.cpp:133), so fractions have to be kept apart
#     by hand: only runs of the SAME fraction may be linked, otherwise a
#     fraction-1 peak of run A gets matched to a fraction-3 peak of run B.
#     See also OpenMS/OpenMS#10043 -- the featureXML -design path is broken too.
# =============================================================================
LINKED=()
for f in "${FRACTIONS[@]}"; do
  IN_ALIGN=()
  IN_LINK=()
  for r in "${RUNS[@]}"; do
    IN_ALIGN+=( "${r}_f${f}.clean.consensusXML" )
    IN_LINK+=(  "${r}_f${f}.al.consensusXML"    )
  done

  # RT alignment, also within the fraction only
  MapAlignerPoseClustering -in "${IN_ALIGN[@]}" -out "${IN_LINK[@]}"

  # NOTE: needs >= 2 maps. A fraction measured in a single run throws
  #       "At least two maps must be given!" -- pass it through unchanged instead.
  FeatureLinkerUnlabeledQT \
      -in "${IN_LINK[@]}" \
      -out "linked_f${f}.consensusXML" \
      -keep_subelements

  LINKED+=( "linked_f${f}.consensusXML" )
done

# Union the fractions COLUMN-wise: ConsensusMap::appendColumns offsets each
# input's column headers, feature handles and map_index, so the merged map keeps
# one column per (file, channel). Rows stay per-fraction; ProteinQuantifier
# collapses the fractions itself via the design (fractions:aggregate).
FileMerger -in "${LINKED[@]}" -out linked.consensusXML -append_method append_cols

# =============================================================================
#  7. Protein inference (basic, non-Bayesian) + picked protein FDR
#     Input is the UNFILTERED Percolator output: picked FDR needs the decoys.
# =============================================================================
ProteinInference \
    -in all.perc.idXML \
    -out proteins.idXML \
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

IDFilter -in proteins.idXML -out protein_groups.idXML \
    -score:protein 0.01 \
    -remove_decoys \
    -delete_unreferenced_peptide_hits

# =============================================================================
#  8. Quantification + QPX (Parquet) export
#     -fractions:aggregate sum adds up the fractions of one fraction group;
#     'best' keeps a single fraction per peptide instead.
#     -out_qpx writes quantms.feature.parquet / quantms.psm.parquet /
#     quantms.pg.parquet. The value contract is enforced by QPXValueValidation;
#     a violation aborts the tool and leaves no files behind.
# =============================================================================
ProteinQuantifier \
    -in linked.consensusXML \
    -protein_groups protein_groups.idXML \
    -design "$DESIGN" \
    -fractions:aggregate sum \
    -peptide_out peptides.csv \
    -out proteins.csv \
    -mztab result.mzTab \
    -out_qpx qpx_out/

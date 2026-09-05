#!/usr/bin/env bash
set -euo pipefail

#before running:
#download Chris_Ecoli_1-2-4.mzML
#download ecoli_k12_uniprot_reviewed.fasta 

mkdir -p metadata

cat > metadata/experimental_design_Chris_Ecoli_1-2-4.tsv <<'EOF'
Fraction_Group	Fraction	Spectra_Filepath	Label	Sample	MSstats_Condition
1	1	work/Chris_Ecoli_1-2-4.centroided.mzML	1	1	light
1	1	work/Chris_Ecoli_1-2-4.centroided.mzML	2	2	medium
1	1	work/Chris_Ecoli_1-2-4.centroided.mzML	3	3	heavy
EOF

#creating decoy DB
DecoyDatabase \
  -in db/ecoli_k12_uniprot_reviewed.fasta \
  -out db/ecoli_k12_target_decoy.fasta
 
#centroiding raw file
#only necessary if profile data: FileInfo -in data/mzml/Chris_Ecoli_1-2-4.mzML
PeakPickerHiRes \
  -in data/mzml/Chris_Ecoli_1-2-4.mzML \
  -out work/Chris_Ecoli_1-2-4.centroided.mzML

# The SILAC labels MUST be variable modifications here, otherwise the heavy
# channel's MS2 spectra stay unidentified and MultiplexResolver will push half
# the multiplets into -out_conflicts.
#   Lys8  = Label:13C(6)15N(2) (K)      Arg10 = Label:13C(6)15N(4) (R)
# For a triplex also add: "Label:2H(4) (K)" (Lys4) and "Label:13C(6) (R)" (Arg6)
#run cometadapter to produce PSMs

CometAdapter \
  -in work/Chris_Ecoli_1-2-4.centroided.mzML \
  -database db/ecoli_k12_target_decoy.fasta \
  -out work/Chris_Ecoli_1-2-4.comet.idXML \
  -comet_executable /usr/share/OpenMS/THIRDPARTY/Comet/comet.exe \
  -enzyme Trypsin \
  -missed_cleavages 2 \
  -precursor_mass_tolerance 10 \
  -precursor_error_units ppm \
  -fragment_mass_tolerance 0.1 \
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

#run peptideindexer
PeptideIndexer \
  -in work/Chris_Ecoli_1-2-4.comet.idXML \
  -fasta db/ecoli_k12_target_decoy.fasta \
  -out work/Chris_Ecoli_1-2-4.comet.indexed.idXML \
  -decoy_string DECOY_ \
  -decoy_string_position prefix \
  -enzyme:name Trypsin \
  -enzyme:specificity full

PSMFeatureExtractor \
  -in work/Chris_Ecoli_1-2-4.comet.indexed.idXML \
  -out work/Chris_Ecoli_1-2-4.comet.features.idXML

#run percolator to identify peptides from shotgun proteomics
PercolatorAdapter \
  -in work/Chris_Ecoli_1-2-4.comet.features.idXML \
  -out work/Chris_Ecoli_1-2-4.percolator.idXML \
  -use_subprocess true \
  -percolator_executable /usr/share/OpenMS/THIRDPARTY/Percolator/percolator \
  -peptide_level_fdrs \

#run IDfilter
IDFilter \
  -in work/Chris_Ecoli_1-2-4.percolator.idXML \
  -out work/Chris_Ecoli_1-2-4.percolator.fdr01.idXML \
  -score:psm 0.01

#run FeatureFinderMultiplex
FeatureFinderMultiplex \
  -in work/Chris_Ecoli_1-2-4.centroided.mzML \
  -out work/Chris_Ecoli_1-2-4.ffm.featureXML \
  -out_multiplets work/Chris_Ecoli_1-2-4.ffm.consensusXML \
  -out_blacklist work/Chris_Ecoli_1-2-4.ffm.blacklist.mzML \
  -algorithm:labels "[][Lys4,Arg6][Lys8,Arg10]" \
  -algorithm:charge 1:4 \
  -algorithm:isotopes_per_peptide 3:6 \
  -algorithm:rt_typical 40 \
  -algorithm:mz_tolerance 6 \
  -algorithm:mz_unit ppm \
  -algorithm:max_nr_labelled_aas 2 \
  -algorithm:spectrum_type centroid

#run IDMapper
IDMapper \
  -in work/Chris_Ecoli_1-2-4.ffm.consensusXML \
  -id work/Chris_Ecoli_1-2-4.percolator.fdr01.idXML \
  -out work/Chris_Ecoli_1-2-4.mapped.consensusXML \
  -rt_tolerance 5 \
  -mz_tolerance 10 \
  -mz_measure ppm \
  -mz_reference precursor \
  -consensus:use_subelements \
  -consensus:annotate_ids_with_subelements

#Run IDconflictresolver to clean up ambiguous peptide annotations
IDConflictResolver \
  -in work/Chris_Ecoli_1-2-4.mapped.consensusXML \
  -out work/Chris_Ecoli_1-2-4.resolved.consensusXML \
  -resolve_method best_score \
  -resolve_between_features off

#Run Multiplexresolver to resolve SILAC multiplex structure
MultiplexResolver \
  -in work/Chris_Ecoli_1-2-4.resolved.consensusXML \
  -in_blacklist work/Chris_Ecoli_1-2-4.ffm.blacklist.mzML \
  -out work/Chris_Ecoli_1-2-4.conflict_resolved.consensusXML \
  -out_conflicts work/Chris_Ecoli_1-2-4.conflicts.consensusXML \
  -algorithm:labels "[][Lys4,Arg6][Lys8,Arg10]" \
  -algorithm:max_nr_labelled_aas 2 \
  -algorithm:mass_tolerance 0.1 \
  -algorithm:mz_tolerance 10 \
  -algorithm:rt_tolerance 5

#Run proteininference
ProteinInference \
  -in work/Chris_Ecoli_1-2-4.percolator.fdr01.idXML \
  -out work/Chris_Ecoli_1-2-4.proteins.idXML \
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
  -Algorithm:treat_charge_variants_separately false \
  -Algorithm:treat_modification_variants_separately false 

#Run IDFilter
IDFilter \
  -in work/Chris_Ecoli_1-2-4.proteins.idXML \
  -out work/Chris_Ecoli_1-2-4.protein_groups.idXML \
  -score:protein 0.01 \
  -remove_decoys \
  -delete_unreferenced_peptide_hits

#Run ProteinQuantifier with QPX output

mkdir -p results/qpx
ProteinQuantifier \
  -in work/Chris_Ecoli_1-2-4.conflict_resolved.consensusXML \
  -protein_groups work/Chris_Ecoli_1-2-4.protein_groups.idXML \
  -design metadata/experimental_design_Chris_Ecoli_1-2-4.tsv \
  -method top \
  -top:N 3 \
  -top:aggregate median \
  -peptide_out results/Chris_Ecoli_1-2-4.peptides.csv \
  -out results/Chris_Ecoli_1-2-4.proteins.csv \
  -mztab results/Chris_Ecoli_1-2-4.mzTab \
  -out_qpx results/qpx/

echo "done"
  
  

#!/bin/bash
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

# =============================================================================
# SD statistics
# =============================================================================

# total interchromosomal SD
# Merge SD regions within the file.
bedtools merge -i SD_frequency/inter_coverage_with_filename.bedgraph > inter.tmp
# Count total number of SDs.
inter_total_lines=$(wc -l < inter.tmp)
# Compute total SD region size.
inter_total_region=$(awk '{sum += ($3 - $2)} END {print sum}' inter.tmp)
# Print results.
echo "total nonoverlapping interchromosomal SD number: $inter_total_lines"
echo "total nonoverlapping interchromosomal SD region: $inter_total_region"

# total intrachromosomal SD
bedtools merge -i SD_frequency/intra_coverage_with_filename.bedgraph > intra.tmp
intra_total_lines=$(wc -l < intra.tmp)
intra_total_region=$(awk '{sum += ($3 - $2)} END {print sum}' intra.tmp)
echo "total nonoverlapping intrachromosomal SD number: $intra_total_lines"
echo "total nonoverlapping intrachromosomal SD region: $intra_total_region"

# total SD
cat inter.tmp intra.tmp | sort -k1,1 -k2,2n | bedtools merge -i - > combined.tmp
total_lines=$(wc -l < combined.tmp)
total_region=$(awk '{sum += ($3 - $2)} END {print sum}' combined.tmp)
inter_intra_overlapped_region=$((inter_total_region + intra_total_region - total_region))
echo "total nonoverlapping SD number: $total_lines"
echo "total nonoverlapping SD region: $total_region"
echo "overlapped region between inter and intra SDs: $inter_intra_overlapped_region"

rm inter.tmp intra.tmp combined.tmp

# =============================================================================
# Korean-specific SD
# =============================================================================

mkdir -p SD_Korean_specific

# Extract Korean-specific SDs.
awk -F'\t' '$5 !~ /HG|CHM|NA/' SD_frequency/inter_coverage_with_filename.bedgraph > SD_Korean_specific/inter_coverage_with_filename.bedgraph
awk -F'\t' '$5 !~ /HG|CHM|NA/' SD_frequency/intra_coverage_with_filename.bedgraph > SD_Korean_specific/intra_coverage_with_filename.bedgraph
# Extract SDs excluding singletons.
awk -F'\t' '$4>1{print $0}' SD_Korean_specific/inter_coverage_with_filename.bedgraph > SD_Korean_specific/inter_coverage_with_filename_excluSingleton.bedgraph
awk -F'\t' '$4>1{print $0}' SD_Korean_specific/intra_coverage_with_filename.bedgraph > SD_Korean_specific/intra_coverage_with_filename_excluSingleton.bedgraph


# total interchromosomal SD
# Maximum SD frequency in the file.
inter_max_freq=$(awk '{print $4}' SD_Korean_specific/inter_coverage_with_filename.bedgraph | sort -nr | head -1)
# Merge SD regions within the file.
bedtools merge -i SD_Korean_specific/inter_coverage_with_filename.bedgraph > inter.tmp
# Count total number of SDs.
inter_total_lines=$(wc -l < inter.tmp)
# Compute total SD region size.
inter_total_region=$(awk '{sum += ($3 - $2)} END {print sum}' inter.tmp)
# excluding singleton
bedtools merge -i SD_Korean_specific/inter_coverage_with_filename_excluSingleton.bedgraph > inter.exSinlge.tmp
exSinlge_inter_total_region=$(awk '{sum += ($3 - $2)} END {print sum}' inter.exSinlge.tmp)

# Print results.
echo "total Korean-specific nonoverlapping interchromosomal SD number: $inter_total_lines"
echo "total Korean-specific nonoverlapping interchromosomal SD region: $inter_total_region (excluding singletons: $exSinlge_inter_total_region)"
echo "maximal frequency of Korean-specific interchromosomal SD region: $inter_max_freq"




# total intrachromosomal SD
intra_max_freq=$(awk '{print $4}' SD_Korean_specific/intra_coverage_with_filename.bedgraph | sort -nr | head -1)
bedtools merge -i SD_Korean_specific/intra_coverage_with_filename.bedgraph > intra.tmp
intra_total_lines=$(wc -l < intra.tmp)
intra_total_region=$(awk '{sum += ($3 - $2)} END {print sum}' intra.tmp)
bedtools merge -i SD_Korean_specific/intra_coverage_with_filename_excluSingleton.bedgraph > intra.exSinlge.tmp
exSinlge_intra_total_region=$(awk '{sum += ($3 - $2)} END {print sum}' intra.exSinlge.tmp)

echo "total Korean-specific nonoverlapping intrachromosomal SD number: $intra_total_lines"
echo "total Korean-specific nonoverlapping intrachromosomal SD region: $intra_total_region (excluding singletons: $exSinlge_intra_total_region)"
echo "maximal frequency of Korean-specific intrachromosomal SD region: $intra_max_freq"

#rm inter.tmp inter.exSingle.tmp intra.tmp intra.exSinlge.tmp

# =============================================================================
# KPP vs HPRC
# =============================================================================

mkdir -p SD_KPP_vs_HPRC

# Extract Korean-specific / HPRC-specific / shared (common) SDs.
awk -F'\t' '$5 !~ /HG|CHM|NA/' SD_frequency/inter_coverage_with_filename.bedgraph > SD_KPP_vs_HPRC/KPP_inter
awk -F'\t' '$5 !~ /HG|CHM|NA/' SD_frequency/intra_coverage_with_filename.bedgraph > SD_KPP_vs_HPRC/KPP_intra
awk -F'\t' '$5 !~ /KPPD|CHM/' SD_frequency/inter_coverage_with_filename.bedgraph > SD_KPP_vs_HPRC/HPRC_inter
awk -F'\t' '$5 !~ /KPPD|CHM/' SD_frequency/intra_coverage_with_filename.bedgraph > SD_KPP_vs_HPRC/HPRC_intra
cat SD_KPP_vs_HPRC/KPP_inter SD_KPP_vs_HPRC/HPRC_inter | sort -k1,1 -k2,2n | bedtools intersect -a SD_frequency/inter_coverage_with_filename.bedgraph -b - -v  > SD_KPP_vs_HPRC/common_inter
cat SD_KPP_vs_HPRC/KPP_intra SD_KPP_vs_HPRC/HPRC_intra | sort -k1,1 -k2,2n | bedtools intersect -a SD_frequency/intra_coverage_with_filename.bedgraph -b - -v  > SD_KPP_vs_HPRC/common_intra

# Extract SDs excluding singletons.
awk -F'\t' '$4>1{print $0}' SD_KPP_vs_HPRC/KPP_inter > SD_KPP_vs_HPRC/KPP_inter_excluSingleton
awk -F'\t' '$4>1{print $0}' SD_KPP_vs_HPRC/KPP_intra > SD_KPP_vs_HPRC/KPP_intra_excluSingleton
awk -F'\t' '$4>1{print $0}' SD_KPP_vs_HPRC/HPRC_inter > SD_KPP_vs_HPRC/HPRC_inter_excluSingleton
awk -F'\t' '$4>1{print $0}' SD_KPP_vs_HPRC/HPRC_intra > SD_KPP_vs_HPRC/HPRC_intra_excluSingleton
awk -F'\t' '$4>1{print $0}' SD_KPP_vs_HPRC/common_inter > SD_KPP_vs_HPRC/common_inter_excluSingleton
awk -F'\t' '$4>1{print $0}' SD_KPP_vs_HPRC/common_intra > SD_KPP_vs_HPRC/common_intra_excluSingleton

# Merge SD regions within the file.
bedtools merge -i SD_KPP_vs_HPRC/KPP_inter > SD_KPP_vs_HPRC/KPP_inter.tmp
bedtools merge -i SD_KPP_vs_HPRC/KPP_intra > SD_KPP_vs_HPRC/KPP_intra.tmp
bedtools merge -i SD_KPP_vs_HPRC/HPRC_inter > SD_KPP_vs_HPRC/HPRC_inter.tmp
bedtools merge -i SD_KPP_vs_HPRC/HPRC_intra > SD_KPP_vs_HPRC/HPRC_intra.tmp
bedtools merge -i SD_KPP_vs_HPRC/common_inter > SD_KPP_vs_HPRC/common_inter.tmp
bedtools merge -i SD_KPP_vs_HPRC/common_intra > SD_KPP_vs_HPRC/common_intra.tmp

bedtools merge -i SD_KPP_vs_HPRC/KPP_inter_excluSingleton > SD_KPP_vs_HPRC/KPP_inter_excluSingleton.tmp
bedtools merge -i SD_KPP_vs_HPRC/KPP_intra_excluSingleton > SD_KPP_vs_HPRC/KPP_intra_excluSingleton.tmp
bedtools merge -i SD_KPP_vs_HPRC/HPRC_inter_excluSingleton > SD_KPP_vs_HPRC/HPRC_inter_excluSingleton.tmp
bedtools merge -i SD_KPP_vs_HPRC/HPRC_intra_excluSingleton > SD_KPP_vs_HPRC/HPRC_intra_excluSingleton.tmp
bedtools merge -i SD_KPP_vs_HPRC/common_inter_excluSingleton > SD_KPP_vs_HPRC/common_inter_excluSingleton.tmp
bedtools merge -i SD_KPP_vs_HPRC/common_intra_excluSingleton > SD_KPP_vs_HPRC/common_intra_excluSingleton.tmp

# Count total number of SDs.
echo "KPP interchromosomal SD number: $(wc -l < SD_KPP_vs_HPRC/KPP_inter.tmp)"
echo "KPP intrachromosomal SD number: $(wc -l < SD_KPP_vs_HPRC/KPP_intra.tmp)"
echo "HPRC interchromosomal SD number: $(wc -l < SD_KPP_vs_HPRC/HPRC_inter.tmp)"
echo "HPRC intrachromosomal SD number: $(wc -l < SD_KPP_vs_HPRC/HPRC_intra.tmp)"
echo "common interchromosomal SD number: $(wc -l < SD_KPP_vs_HPRC/common_inter.tmp)"
echo "common intrachromosomal SD number: $(wc -l < SD_KPP_vs_HPRC/common_intra.tmp)"

echo "KPP interchromosomal SD number excluding singletons: $(wc -l < SD_KPP_vs_HPRC/KPP_inter_excluSingleton.tmp)"
echo "KPP intrachromosomal SD number excluding singletons: $(wc -l < SD_KPP_vs_HPRC/KPP_intra_excluSingleton.tmp)"
echo "HPRC interchromosomal SD number excluding singletons: $(wc -l < SD_KPP_vs_HPRC/HPRC_inter_excluSingleton.tmp)"
echo "HPRC intrachromosomal SD number excluding singletons: $(wc -l < SD_KPP_vs_HPRC/HPRC_intra_excluSingleton.tmp)"
echo "common interchromosomal SD number excluding singletons: $(wc -l < SD_KPP_vs_HPRC/common_inter_excluSingleton.tmp)"
echo "common intrachromosomal SD number excluding singletons: $(wc -l < SD_KPP_vs_HPRC/common_intra_excluSingleton.tmp)"

# Compute total SD region size.
echo "KPP interchromosomal SD region: $(awk '{sum += ($3 - $2)} END {print sum}' SD_KPP_vs_HPRC/KPP_inter.tmp) bp"
echo "KPP intrachromosomal SD region: $(awk '{sum += ($3 - $2)} END {print sum}' SD_KPP_vs_HPRC/KPP_intra.tmp) bp"
echo "HPRC interchromosomal SD region: $(awk '{sum += ($3 - $2)} END {print sum}' SD_KPP_vs_HPRC/HPRC_inter.tmp) bp"
echo "HPRC intrachromosomal SD region: $(awk '{sum += ($3 - $2)} END {print sum}' SD_KPP_vs_HPRC/HPRC_intra.tmp) bp"
echo "common interchromosomal SD region: $(awk '{sum += ($3 - $2)} END {print sum}' SD_KPP_vs_HPRC/common_inter.tmp) bp"
echo "common intrachromosomal SD region: $(awk '{sum += ($3 - $2)} END {print sum}' SD_KPP_vs_HPRC/common_intra.tmp) bp"

echo "KPP interchromosomal SD region excluding singletons: $(awk '{sum += ($3 - $2)} END {print sum}' SD_KPP_vs_HPRC/KPP_inter_excluSingleton.tmp) bp"
echo "KPP intrachromosomal SD region excluding singletons: $(awk '{sum += ($3 - $2)} END {print sum}' SD_KPP_vs_HPRC/KPP_intra_excluSingleton.tmp) bp"
echo "HPRC interchromosomal SD region excluding singletons: $(awk '{sum += ($3 - $2)} END {print sum}' SD_KPP_vs_HPRC/HPRC_inter_excluSingleton.tmp) bp"
echo "HPRC intrachromosomal SD region excluding singletons: $(awk '{sum += ($3 - $2)} END {print sum}' SD_KPP_vs_HPRC/HPRC_intra_excluSingleton.tmp) bp"
echo "common interchromosomal SD region excluding singletons: $(awk '{sum += ($3 - $2)} END {print sum}' SD_KPP_vs_HPRC/common_inter_excluSingleton.tmp) bp"
echo "common intrachromosomal SD region excluding singletons: $(awk '{sum += ($3 - $2)} END {print sum}' SD_KPP_vs_HPRC/common_intra_excluSingleton.tmp) bp"

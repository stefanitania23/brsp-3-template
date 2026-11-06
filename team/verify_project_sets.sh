#!/usr/bin/env bash
# =============================================================================
#  BRSP: verify the four Week 4-5 project dataset sets  (TEACHING TEAM ONLY)
# =============================================================================
#  For each genome in the four curated sets, this script:
#    1. checks it is a RefSeq "Complete Genome" (and finds V. harveyi ATCC 33843)
#    2. downloads the genome and reports replicons, size and 16S copy number
#    3. builds the expected 16S tree for each set (longest copy per genome,
#       found with barrnap, the same rRNA finder Prokka uses)
#    4. writes the NCBI download links Galaxy learners will paste
#
#  Run it in a BRSP codespace (the tools are already installed):
#      bash team/verify_project_sets.sh
#
#  Time: about 10-20 minutes, mostly downloads. Results go to
#  ~/project-sets-check/ (outside the repo, so nothing is committed by accident).
#  Send results/report.tsv and results/trees.txt back for review.
# =============================================================================
set -uo pipefail

OUT="$HOME/project-sets-check"
mkdir -p "$OUT/genomes" "$OUT/16S" "$OUT/results"
REPORT="$OUT/results/report.tsv"
TREES="$OUT/results/trees.txt"
export JAVA_TOOL_OPTIONS="-Xlog:disable -Xlog:all=warning:stderr"

# set  label                                 accession
SETS="
A  Lactiplantibacillus_plantarum_WCFS1      GCF_000203855.3
A  Lacticaseibacillus_rhamnosus_GG          GCF_000026505.1
A  Lactobacillus_acidophilus_NCFM           GCF_000011985.1
A  Limosilactobacillus_reuteri_DSM20016     GCF_000016825.1
A  Lactococcus_lactis_IL1403                GCF_000006865.1
A  OUTGROUP_Bacillus_subtilis_168           GCF_000009045.1
B  Vibrio_cholerae_N16961                   GCF_000006745.1
B  Vibrio_parahaemolyticus_RIMD2210633      GCF_000196095.1
B  Vibrio_vulnificus_CMCP6                  GCF_000039765.1
B  Vibrio_harveyi_ATCC33843                 LOOKUP
B  Aliivibrio_fischeri_ES114                GCF_000011805.1
B  OUTGROUP_Escherichia_coli_K12            GCF_000005845.2
C  Mycobacterium_tuberculosis_H37Rv         GCF_000195955.2
C  Mycobacterium_bovis_AF2122_97            GCF_000195835.3
C  Mycobacterium_leprae_TN                  GCF_000195855.1
C  Mycolicibacterium_smegmatis_MC2_155      GCF_000015005.1
C  Mycobacteroides_abscessus_ATCC19977      GCF_000069185.1
C  OUTGROUP_Corynebacterium_glutamicum_ATCC13032 GCF_000011325.1
D  Bacillus_anthracis_Ames_Ancestor         GCF_000008445.1
D  Bacillus_cereus_ATCC14579                GCF_000007825.1
D  Bacillus_thuringiensis_97_27             GCF_000008505.1
D  Bacillus_subtilis_168                    GCF_000009045.1
D  Bacillus_licheniformis_ATCC14580         GCF_000011645.1
D  OUTGROUP_Staphylococcus_aureus_NCTC8325  GCF_000013425.1
"

# Pull one field out of a datasets JSON line without needing a JSON parser
jfield() { grep -o "\"$1\":\"[^\"]*\"" | head -n 1 | sed "s/\"$1\":\"//; s/\"$//"; }

# Find the RefSeq complete genome of V. harveyi ATCC 33843
lookup_harveyi() {
  datasets summary genome taxon "Vibrio harveyi" --assembly-source refseq \
    --assembly-level complete --as-json-lines 2> /dev/null \
    | grep -E 'ATCC 33843|ATCC33843' | head -n 1 | jfield accession
}

printf "set\tlabel\taccession\tassembly_level\tassembly_name\torganism\tstrain\treplicons\tsize_bp\t16S_copies\tlongest_16S_bp\tOK\tgalaxy_download_link\n" > "$REPORT"

echo "$SETS" | while read -r SET LABEL ACC; do
  [ -z "${SET:-}" ] && continue
  echo "=== Set $SET: $LABEL"

  if [ "$ACC" = "LOOKUP" ]; then
    ACC=$(lookup_harveyi)
    if [ -z "$ACC" ]; then
      echo "   Could not find a RefSeq complete genome for V. harveyi ATCC 33843"
      printf "%s\t%s\tNOT_FOUND\t\t\t\t\t\t\t\t\tCHECK\t\n" "$SET" "$LABEL" >> "$REPORT"
      continue
    fi
    echo "   V. harveyi ATCC 33843 = $ACC"
  fi

  # 1. Metadata
  META=$(datasets summary genome accession "$ACC" --as-json-lines 2> /dev/null | head -n 1)
  LEVEL=$(echo "$META" | jfield assemblyLevel)
  ASMNAME=$(echo "$META" | jfield assemblyName)
  ORG=$(echo "$META" | jfield organismName)
  STRAIN=$(echo "$META" | jfield strain)

  # 2. Genome download (cached between runs)
  FNA="$OUT/genomes/$LABEL.fna"
  if [ ! -s "$FNA" ]; then
    TMP="$OUT/genomes/tmp_$LABEL"
    rm -rf "$TMP" && mkdir -p "$TMP"
    datasets download genome accession "$ACC" --include genome \
      --filename "$TMP/g.zip" > /dev/null 2>&1
    unzip -o -q "$TMP/g.zip" -d "$TMP" 2> /dev/null
    cat "$TMP"/ncbi_dataset/data/"$ACC"/*_genomic.fna > "$FNA" 2> /dev/null
    rm -rf "$TMP"
  fi
  REPL=$(grep -c ">" "$FNA" 2> /dev/null); REPL=${REPL:-0}
  SIZE=$(grep -v ">" "$FNA" 2> /dev/null | tr -d '\n' | wc -c)

  # 3. 16S genes with barrnap; keep the longest full-length copy
  # (read positions from barrnap's GFF table, which names 16S the same way in
  #  every barrnap version, then cut the sequences out with seqkit)
  barrnap --kingdom bac --threads 2 --quiet "$FNA" > "$OUT/16S/${LABEL}_rrna.gff" 2> /dev/null
  awk -F'\t' '$3=="rRNA" && $9 ~ /Name=16S_rRNA/ {print $1"\t"$4-1"\t"$5"\t16S\t0\t"$7}' \
    "$OUT/16S/${LABEL}_rrna.gff" > "$OUT/16S/${LABEL}_16S.bed"
  seqkit subseq --quiet --bed "$OUT/16S/${LABEL}_16S.bed" "$FNA" 2> /dev/null \
    > "$OUT/16S/${LABEL}_16S_all.fa"
  N16=$(grep -c ">" "$OUT/16S/${LABEL}_16S_all.fa" 2> /dev/null); N16=${N16:-0}
  seqkit sort --quiet --by-length --reverse "$OUT/16S/${LABEL}_16S_all.fa" \
    | seqkit head -n 1 | seqkit replace -p '.+' -r "$LABEL" > "$OUT/16S/${LABEL}_16S.fa"
  LONGEST=$(seqkit fx2tab -n -l "$OUT/16S/${LABEL}_16S.fa" 2> /dev/null | cut -f2)

  # Galaxy link: NCBI FTP path built from the accession and assembly name
  D=${ACC#GCF_}; D=${D%%.*}
  LINK="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/${D:0:3}/${D:3:3}/${D:6:3}/${ACC}_${ASMNAME// /_}/${ACC}_${ASMNAME// /_}_genomic.fna.gz"

  OK="yes"
  [ "$LEVEL" != "Complete Genome" ] && OK="CHECK"
  [ "$N16" -lt 1 ] && OK="CHECK"
  [ "$REPL" -lt 1 ] && OK="CHECK"
  echo "   $LEVEL | $REPL replicon(s) | $SIZE bp | 16S copies: $N16 | longest: ${LONGEST:-none} bp | $OK"

  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$SET" "$LABEL" "$ACC" "$LEVEL" "$ASMNAME" "$ORG" "$STRAIN" "$REPL" "$SIZE" \
    "$N16" "${LONGEST:-}" "$OK" "$LINK" >> "$REPORT"
done

# 4. Expected tree per set
: > "$TREES"
for SET in A B C D; do
  LABELS=$(echo "$SETS" | awk -v s="$SET" '$1==s {print $2}')
  : > "$OUT/16S/set_${SET}_all.fa"
  for L in $LABELS; do cat "$OUT/16S/${L}_16S.fa" >> "$OUT/16S/set_${SET}_all.fa" 2> /dev/null; done
  mafft --auto "$OUT/16S/set_${SET}_all.fa" > "$OUT/16S/set_${SET}_aligned.fa" 2> /dev/null
  FastTree -nt -gtr "$OUT/16S/set_${SET}_aligned.fa" > "$OUT/results/set_${SET}_tree.nwk" 2> /dev/null
  {
    echo "=== Set $SET"
    seqkit fx2tab -n -l "$OUT/16S/set_${SET}_aligned.fa" | awk '{print "   aligned: " $0}'
    echo "   tree: $(cat "$OUT/results/set_${SET}_tree.nwk")"
    echo
  } >> "$TREES"
done

echo
echo "================================================================"
echo " Done. Genomes marked CHECK need a look before the course."
echo "   Summary table : $REPORT"
echo "   Trees         : $TREES  (and set_A..D_tree.nwk for iTOL)"
echo "================================================================"
cut -f1,2,3,4,8,9,10,11,12 "$REPORT"
echo
cat "$TREES"

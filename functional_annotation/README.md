## Ancestral protein and CDS fasta files generation

Before performing the SnpEff functional annotation, we need to obtain the longest peptide and CDS files containing the derived alleles resulting from polarization to avoid duplicate annotations. We follow CNAG's team script [CDS2seq.v2.pl](https://github.com/cnag-aat/scripts/blob/main/CDS2seq.v2.pl) to obtain the ancestral files from the GFF3 and the ancestral version of reference genome and then select the longest peptide. Finally, we generate a GFF3 file that contains only the information for the selected transcripts, using the custom script [gff_longest_single_transcript.sh](https://github.com/luciamayorf/Variant_calling_and_filtering/tree/main/functional_annotation/scripts/gff_longest_single_transcript.sh).

```bash
# obtain the ancestral version of CDS and protein FASTA files
perl CDS2seq.v2.pl -i LYPA1_2A.FA.gff3 -f ancestral_mLynPar1.2.scaffolds.revcomp.scaffolds.fa

# Select the longest peptide
awk '/^>/ {if (seq) print seq; printf "%s ", $0; seq=""; next} {seq=seq""$0} END {if (seq) print seq}' LYPA1_2A.FA.pep.fa > LYPA1_2A_tab.pep.fa

for i in $(sed 's/\(>LYPA1_2A[0-9]*\)P[0-9]*/\1/' LYPA1_2A_tab.pep.fa | cut -f1 -d' ' | sort -u) ; do 
    grep "${i}" LYPA1_2A_tab.pep.fa | sed 's/partial_cds //' | awk '(length($2) > max_length) { max_length = length($2); max_line = $0 } END { print max_line }'  >> LYPA1_2A_tab.longest.pep.fa
done

awk '{print $1"\n"$2}' LYPA1_2A_tab.longest.pep.fa > LYPA1_2A.longest.pep.fa

# Select the longest transcript file
for i in $(grep ">"  LYPA1_2A.longest.pep.fa | sed 's/>//'); do
    awk -v id="${i}" -v RS='>' -v ORS='' '$1 == id {print ">"$0}' LYPA1_2A.FA.cds.fa
done > LYPA1_2A.longest.cds.fa

# Generate the gff3 file containing only the longest proteins and the transcript that codes for that isoform. If there is more than one transcript coding for the same protein, we arbitrary decide to choose the first one that appears in the gff3 file.
sbatch -t 04:00:00 -c 1 --mem=500M /home/csic/eye/lmf/scripts/functional_annotation/ancestral_functional_annotation/gff_longest_single_transcript.sh

#  check that gff3 file is correctly generated
awk '$3 == "transcript"' LYPA1_2A.longest.isoform_single_transcript.gff3 | wc -l # 23558 
awk '$3 == "gene"' LYPA1_2A.longest.isoform_single_transcript.gff3 | wc -l # 23558 
awk '$3 == "gene"' LYPA1_2A.longest.isoform_single_transcript.gff3 | cut -f9 | sort | uniq | wc -l # 23558 
```

## Database building

The Iberian lynx ancestral version of the reference genome (mLynPar1.2) is not found within the SnpEff database. We need to build the database using the reference genome and the annotation file. 

For that, we first need to modify the snpEff.config file to include the new database. 
```bash
module load snpeff/5.0
# I don't have the permissions to write the file, I need to create a copy in my $STORE.
cp /opt/cesga/2020/software/Core/snpeff/5.0/snpEff.config /mnt/netapp1/Store_CSIC/home/csic/eye/lmf/snpEff/

# add these lines at the end of the config file:
"# Lynx_pardinus, version mLynPar1.2
LYPA1_2A_anc.genome : Iberian lynx ancestral"

# Move and rename all the generated to the snpeff configuration folder
mkdir -p /mnt/netapp1/Store_CSIC/home/csic/eye/lmf/snpEff/data/LYPA1_2A_anc

# Copy the ancestral genome, longest transcript file, longest peptide file and gff3 to the snpEff data folder
cp /mnt/netapp2/Store_csebdjgl/lucia/polarization/ancestral_mLynPar1.2.scaffolds.revcomp.scaffolds.fa /mnt/netapp1/Store_CSIC/home/csic/eye/lmf/snpEff/data/LYPA1_2A_anc/sequences.fa
cp /mnt/netapp2/Store_csebdjgl/lucia/polarization/LYPA1_2A.longest.cds.fa /mnt/netapp1/Store_CSIC/home/csic/eye/lmf/snpEff/data/LYPA1_2A_anc/cds.fa
cp /mnt/netapp2/Store_csebdjgl/lucia/polarization/LYPA1_2A.longest.pep.fa /mnt/netapp1/Store_CSIC/home/csic/eye/lmf/snpEff/data/LYPA1_2A_anc/protein.fa
cp /mnt/netapp2/Store_csebdjgl/lucia/polarization/LYPA1_2A.longest.isoform_single_transcript.gff3 /mnt/netapp1/Store_CSIC/home/csic/eye/lmf/snpEff/data/LYPA1_2A_anc/genes.gff

# Before building the database, I need to change the cds and protein files to have the transcript name instead of the product name (they need to match, otherwise the database building won't work). 

# Step 1: Create a mapping file from IDs in cds.fa (the product names) to transcripts in genes.gff
awk '/^>/ {print substr($1,2)}' cds.fa | grep -wFf - genes.gff | cut -f9 | cut -f4,1 -d';' | sed 's/ID=//; s/product=//' | awk -F '[;]' '{print $2"\t"$1}' > id_to_transcript.tsv

# Step 2: Use awk to replace IDs in cds.fa with transcripts, based on the mapping file
awk 'BEGIN{FS=OFS="\t"} 
    NR==FNR {map[$1]=$2; next} 
    /^>/ {
        split($0, parts, " ", seps); 
        sub(/^>/, "", parts[1]); 
        if(parts[1] in map) 
            print ">" map[parts[1]] seps[1] parts[2]; 
        else 
            print ">" parts[1] seps[1] parts[2]; 
    } 
    !/^>/ {print}' id_to_transcript.tsv cds.fa > cds_replaced.fa

mv cds_replaced.fa cds.fa

# we have to do the same for the protein.fa file, change all the product names to transcript names
awk 'BEGIN{FS=OFS="\t"} 
    NR==FNR {map[$1]=$2; next} 
    /^>/ {
        split($0, parts, " ", seps); 
        sub(/^>/, "", parts[1]); 
        if(parts[1] in map) 
            print ">" map[parts[1]] seps[1] parts[2]; 
        else 
            print ">" parts[1] seps[1] parts[2]; 
    } 
    !/^>/ {print}' id_to_transcript.tsv protein.fa > protein_replaced.fa

mv protein_replaced.fa protein.fa
```

Then we can build the database using the custom script [snpeff_build_database_ancestral.sh](https://github.com/luciamayorf/Variant_calling_and_filtering/blob/main/functional_annotation/scripts/snpeff_build_database_ancestral.sh).
```bash
# build the database using the following command in a compute node
sbatch -t 00:05:00 --mem 10G /home/csic/eye/lmf/scripts/functional_annotation/ancestral_functional_annotation/snpeff_build_database_ancestral.sh 

# check the database
java -Xmx16g -jar $EBROOTSNPEFF/snpEff.jar dump LYPA1_2A_anc -c /mnt/netapp1/Store_CSIC/home/csic/eye/lmf/snpEff/snpEff.config | less -S 
grep "Error"  /mnt/lustre/scratch/nlsas/home/csic/eye/lmf/logs/functional_annotation/ancestral_functional_annotation/slurm-8047409.out
# Percentage of errors: 0.2589 % for both CDS and proteins. 61 errors found
```

## Running SnpEff

```bash
SNPeff_dir="/mnt/netapp1/Store_CSIC/home/csic/eye/lmf/snpEff"
vcf_dir="/mnt/netapp2/Store_csebdjgl/lynx_genome/lynx_data/mLynPar1.2_ref_vcfs/novogene_lp_sept23/functional_annotation/ancestral_functional_annotation"

java -Xmx16g -jar $EBROOTSNPEFF/snpEff.jar LYPA1_2A_anc \
 -v -c $SNPeff_dir/snpEff.config \
 -s "$SNPeff_dir/data/LYPA1_2A_anc/c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_bigChr_polarized.html" \
 -csvStats "$SNPeff_dir/data/LYPA1_2A_anc/c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_bigChr_polarized.csv" \
 $vcf_dir/c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_bigChr_polarized.vcf.gz > $vcf_dir/c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_bigChr_polarized_ann.vcf.gz
```


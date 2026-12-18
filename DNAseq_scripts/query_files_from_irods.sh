#!/bin/bash
# Query the iRODS collection for files from PacBio or DRAGEN pipelines produced by TCAG

LIMSID=$1
PROJECT=$2
PIPELINE=$3

if [ "$PIPELINE" = "pacbio" ]; then
    OUT=/hpf/largeprojects/tgnode/sandbox/mcouse_analysis/files_from_irods/${PROJECT}/iRods_paths/${LIMSID}_PacBio_files.txt
    echo "Filepaths will be saved to $OUT"

    # retrieve deep variant joint-genotyped VCF
    { iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%small_variants.phased.vcf.gz%'" | grep 'fam\|cohort' > $OUT; } || { iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%deepvariant.phased.vcf.gz%'" | grep 'fam\|cohort' > $OUT; } || { iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%deepvariant.glnexus.phased.vcf.gz%'" | grep 'fam\|cohort' > $OUT; } || { iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%small_variants.phased.vcf.gz%'" | grep -v 'fam\|cohort' | grep -E '\.vcf\.gz(\.tbi)?$' > $OUT; }

    # retrieve joint-genotyped SV VCF
    { iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%structural_variants.phased.vcf.gz%'" | grep 'fam\|cohort' >> $OUT; } || { iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%pbsv.phased.vcf.gz%'" | grep 'fam\|cohort' >> $OUT; } || { iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%structural_variants.phased.vcf.gz%'" | grep -v 'fam\|cohort' | grep -E '\.vcf\.gz(\.tbi)?$' >> $OUT; }

    # retrieve BAMs
    { iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%haplotagged.bam%'" >> $OUT; } || { iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%aligned.haplotagged.bam%'" >> $OUT; }

    # retrieve CNV VCFs
    { iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%hificnv.vcf.gz%'" >> $OUT; } || { iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like 'hificnv%.vcf.gz%'" >> $OUT; }

    # retrieve TRGT VCFs and spanning BAMs
    { iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%trgt.sorted.phased.vcf.gz%'" >> $OUT; } || { iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%trgt.sorted.vcf.gz%'" >> $OUT; }
    iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%.trgt.spanning.sorted.bam%'" >> $OUT

elif [ "$PIPELINE" = "dragen" ]; then
    OUT=/hpf/largeprojects/tgnode/sandbox/mcouse_analysis/files_from_irods/${PROJECT}/iRods_paths/${LIMSID}_DRAGEN_files.txt
    echo "Filepaths will be saved to $OUT"

    # retrieve joint-genotyped and singleton small variant VCFs
    iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%hard-filtered.vcf.gz%'" | grep -E '\.hard-filtered\.vcf\.gz(\.tbi)?$' > $OUT

    # retrieve joint-genotyped and singleton SV VCFs
    iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%sv.vcf.gz%'" | grep -E '\.sv\.vcf\.gz(\.tbi)?$' >> $OUT
    iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%sv.with-inv.vcf.gz%'" | grep -E '\.sv\.with-inv\.vcf\.gz(\.tbi)?$' >> $OUT

    # retrieve joint-genotyped and singleton CNV VCFs
    iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%cnv.vcf.gz%'" | grep -E '\.cnv\.vcf\.gz(\.tbi)?$' >> $OUT

    # retrieve per-sample CRAMs and indexes
    iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%cram%'" | grep -E '\.cram(\.crai)?$' >> $OUT

    # retrieve per-sample repeat VCFs
    iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%repeats.vcf.gz%'" | grep -E '\.repeats\.vcf\.gz(\.tbi)?$' >> $OUT

    # retrieve per-sample or batch-level metrics TSVs
    iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%metrics.tsv%'" | grep -E '\.metrics\.tsv$' >> $OUT

    # retrieve per-sample metrics CSVs used to generate metrics TSVs when needed
    iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%mapping_metrics.csv%'" | grep -E '\.mapping_metrics\.csv$' >> $OUT
    iquest "%s/%s" "SELECT COLL_NAME, DATA_NAME where COLL_NAME like '%$LIMSID%' and DATA_NAME like '%wgs_coverage_metrics.csv%'" | grep -E '\.wgs_coverage_metrics\.csv$' >> $OUT

else
    echo "Please specify pacbio or dragen as the third argument"
    exit 1
fi

grep -v -e CAT_NO_ROWS_FOUND -e '^/resarchivezone/trash/' $OUT > $OUT.tmp
mv $OUT.tmp $OUT


---
permalink: /about/
title: About
layout: base
---

# About RatGTEx

RatGTEx brings together RNA sequencing and genotype data from multiple rat studies. We process the data with a common pipeline so you can compare RNA phenotypes and their genetic associations (xQTLs) across tissues.

**Release v5** covers {{ site.data.release.tissues | size }} tissues and {{ site.data.release.modalities | size }} RNA modalities. It adds amygdala, heart and ventromedial hypothalamus, and measures two additional features of RNA processing, intron retention and RNA editing.

[Browse rats and samples](/about/samples/) · [Download v5 data](/download/) · [Data use and citations](/#data-use)

## How we process the data

We check sample quality and identity, align reads to GRCr8 (rn8) and combine source datasets for the same tissue. For example, the nucleus accumbens analysis pools NAcc1 through NAcc4. The [tissue table](/#tissues) lists the contributing studies and sample counts after quality control.

We use [Pantry](https://github.com/PejLab/Pantry) to quantify RNA phenotypes and map xQTLs with Round 11.3 genotypes. We test cis associations separately for each modality and in a joint analysis across modalities. In the joint analysis, phenotypes from different modalities can contribute independent signals for the same gene.

For processing steps and parameters, see [ratgtex-pipeline](https://github.com/daniel-munro/ratgtex-pipeline). The [ratgtex-server-data](https://github.com/daniel-munro/ratgtex-server-data) repository describes how we prepare the downloads and [API](/about/api/). Differences in processing and reference annotations can change results from the [original studies](/download/study-data/).

## Working with v5 files {#data-specs}

### Phenotypes and sample IDs

Choose a tissue and modality under [Files by tissue](/download/#tissues). Each compressed BED matrix starts with chromosome, start, end and phenotype ID, followed by one column per rat. Match the column labels to `rat_id` in the [sample table](/about/samples/) to find the source dataset and sequencing accessions.

- Use **unnormalized** values for measurements in their original units, such as transcripts per million (TPM) for gene expression.
- Use **normalized** values for the phenotypes used in QTL mapping. The covariate files are available alongside each matrix.
- Use **log₂ counts** for allelic fold change analysis. These values are log₂(read count + 1).

Join the annotation TSV to a matrix by `phenotype_id`. IDs take the form `modality~gene_id` or `modality~gene_id__feature`. The annotation gives the gene ID and indicates which matrices contain each phenotype. For example, a row with `unnormalized = 1` and `normalized = 0` appears only in the unnormalized matrix.

### Choosing an association table

| Question | File | What each row represents |
| --- | --- | --- |
| What is the strongest cis association? | `cis_top` | One lead association per gene and tissue, even when it is not significant |
| Are there additional cis signals? | `cis_independent` | A conditionally independent signal and its rank within the gene and tissue |
| Which cis pairs pass the significance threshold? | `cis_significant` | A variant–phenotype pair that passes the nominal threshold for that analysis |
| Which trans associations were reported? | `trans` | A variant–phenotype pair from the trans analysis |
{: .table .table-sm }

The [cis summary tables](/download/#cis) include separate downloads for each modality and for the cross-modality analysis. In the latter, `modality` identifies the phenotype selected for each signal. The [pair tables](/download/#tissues) are organized by tissue and modality.

Use `pval_nominal` for the nominal p-value, `slope` for the estimated effect and `slope_se` for its standard error. Top associations also include the gene-level q-value (`qval`). Expression summaries report log₂ allelic fold change (`log2_afc`) when available.

### Coordinates and distances

Variant positions are one-based. BED intervals are zero-based and half-open. They describe the interval used for mapping. For RNA editing, read the editing site from `phenotype_id` because the mapping interval can instead mark the gene’s transcription start site (TSS).

In cis tables, `tss_distance` is the variant position minus the TSS on the plus strand and the reverse on the minus strand. The fields `start_distance` and `end_distance`, when present, refer to the phenotype interval.

## Reference files by release

v5 and v4 share the GRCr8 assembly but use different RefSeq annotations. To reproduce an analysis, use the GTF for the corresponding release. The links below download compressed reference files. The v5 pipeline converts RefSeq sequence identifiers to chromosome names such as `chr1`.

| Release | Assembly (FASTA) | Accession | Gene annotations (GTF) |
| --- | --- | --- | --- |
| [v5](/download/) | [GRCr8](https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/10116/GCF_036323735.1-RS_2026_08/GCF_036323735.1_GRCr8_genomic.fna.gz) | GCF_036323735.1 | [RefSeq RS_2026_08](https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/10116/GCF_036323735.1-RS_2026_08/GCF_036323735.1_GRCr8_genomic.gtf.gz) |
| [v4](/download/v4/) | [GRCr8](https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/10116/GCF_036323735.1-RS_2024_02/GCF_036323735.1_GRCr8_genomic.fna.gz) | GCF_036323735.1 | [RefSeq RS_2024_02](https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/10116/GCF_036323735.1-RS_2024_02/GCF_036323735.1_GRCr8_genomic.gtf.gz) |
| [v3](/download/v3/) | [mRatBN7.2](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/015/227/675/GCF_015227675.2_mRatBN7.2/GCF_015227675.2_mRatBN7.2_genomic.fna.gz) | GCF_015227675.2 | [RefSeq](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/015/227/675/GCF_015227675.2_mRatBN7.2/GCF_015227675.2_mRatBN7.2_genomic.gtf.gz) |
| [v2](/download/v2/) | [mRatBN7.2](http://ftp.ensembl.org/pub/release-108/fasta/rattus_norvegicus/dna/Rattus_norvegicus.mRatBN7.2.dna.toplevel.fa.gz) | GCA_015227675.2 | [Ensembl 108](http://ftp.ensembl.org/pub/release-108/gtf/rattus_norvegicus/Rattus_norvegicus.mRatBN7.2.108.gtf.gz) |
| [v1](/download/v1/) | [Rnor_6.0](http://ftp.ensembl.org/pub/release-99/fasta/rattus_norvegicus/dna/Rattus_norvegicus.Rnor_6.0.dna.toplevel.fa.gz) | GCA_000001895.4 | [Ensembl 99](http://ftp.ensembl.org/pub/release-99/gtf/rattus_norvegicus/Rattus_norvegicus.Rnor_6.0.99.gtf.gz) |
{: .table .table-sm .w-auto }

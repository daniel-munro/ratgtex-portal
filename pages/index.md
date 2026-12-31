---
permalink: /
layout: base
---

<h1 class="text-center mt-4">
    <img src="/assets/images/RatGTExPortal.png" class="img-fluid" width="500px" alt="RatGTEx Portal">
</h1>

This portal provides a multimodal collection of RNA phenotypes (gene expression, alternative splicing, etc.), xQTLs for those phenotypes, and TWAS results for multiple rat tissues. It is managed by the [NIDA Center of Excellence for Genetics, Genomics, and Epigenetics of Substance Use Disorders in Outbred Rats (P30DA060810)](https://ratgenes.org).

#### <span class="badge text-bg-warning">Data Release v5</span>

RatGTEx v5 covers {{ site.data.release.tissues | size }} tissues and {{ site.data.release.modalities | size }} RNA modalities on GRCr8. This release adds amygdala, heart and ventromedial hypothalamus, plus intron retention and RNA editing. Explore the [xQTL dashboard](/xqtl-dashboard/) or [download the results](/download/).

Download [genetically predicted RNA phenotypes](/predict/) for {{ site.data.predictions.rat_count }} rats in Round {{ site.data.predictions.round }}, or browse [earlier releases](/download/v4/).

### Tissues

<div class="table-responsive">
<table class="table table-sm tissue-table w-auto">
    <caption>All sample counts are post-QC. * Samples from multiple studies were analyzed together. Counts in parentheses show each study’s contribution.</caption>
    <thead><tr><th>Tissue</th><th>ID</th><th>Samples</th><th>Originating studies</th></tr></thead>
    <tbody>
    {% for t in site.data.release.tissues %}
        <tr><td>{{ t.name }}</td><td>{{ t.tissue }}</td><td>{{ t.sample_count }}{% if t.source_datasets.size > 1 %}*{% endif %}</td>
        <td>
        {% for source in t.source_datasets %}
            {{ site.data.tissue_studies[source] | default: "—" }}{% if t.source_datasets.size > 1 %}&nbsp;({{ site.data.release.sources[source] }}){% endif %}{% unless forloop.last %},{% endunless %}
        {% endfor %}
        </td></tr>
    {% endfor %}
    </tbody>
</table>
</div>

### Data Use

For the datasets above whose originating study has been published (see below), you may use the data in your studies by citing the originating study and the [RatGTEx preprint](https://www.biorxiv.org/content/10.64898/2026.11.05.764420v1). For the other datasets, contact us about whether, when, and how you may use them.

### Associated Studies

The raw data for the tissues in this portal come from multiple studies. The processed data, however, may differ from the results reported in each study for a couple reasons:

1. Different processing decisions could be made for each study, while the data in this portal are processed uniformly to facilitate comparison across tissues.
2. The published study results are immutable, while new versions of data in this portal may be released, for example to improve quality or to use updated reference genome and annotations.

Nevertheless, we also host the original results from individual studies on the [Download](/download/#studies) page when available.

More info on the [ratgenes.org eQTL page](https://ratgenes.org/research-projects/eqtl/). Additional publications will be posted when available.

##### Munro et al. (2022) {#P50DA037844-y1-5}

- Publication: [The regulatory landscape of multiple brain regions in outbred heterogeneous stock rats](https://academic.oup.com/nar/article/50/19/10882/6764417)
- Investigator: Hao Chen, UTHSC ([P50DA037844 Y1-5, Project 2](https://ratgenes.org/research-projects/rp2/))
- Prior experience/treatment: Naive
- Sex ratio: 43 Female, 45 Male
- Age: Mean 86.3 days, SD 3.1
- Tissues: IL, LHb, NAcc1, OFC, PL1

##### <a id="P50DA037844-y6-10-proj1" href="https://ratgenes.org/research-projects/rp1new/">P50DA037844 Y6-10, Project 1</a>: Neurogenetic Substrates of Cocaine Addiction

- Investigator: Paul Meyer, University at Buffalo
- Prior experience/treatment: Exposure to cocaine
- Sex ratio: 74 Female, 75 Male
- Tissues: IC, NAcc4, pVTA2

##### <a id="P50DA037844-y6-10-proj2" href="https://ratgenes.org/research-projects/rp2/">P50DA037844 Y6-10, Project 2</a>: Socially-acquired nicotine self-administration

- Investigator: Hao Chen, UTHSC
- Prior experience/treatment: Naive
- Sex ratio: 84 Female, 81 Male
- Tissues: NAcc3, PL3, pVTA1

##### <a id="pilot-twas" href="https://ratgenes.org/2020-pilot-grants-awarded/">Pilot: Creating the dataset for TWAS in HS rats</a>

- Investigator: Francesca Telese, UCSD
- Prior experience/treatment: Naive
- Sex ratio: 176 Female, 168 Male
- Tissue: Brain

##### Hong-Le et al. (2023) {#R01DK106386}

- Publication: [Genetic mapping of multiple traits identifies novel genes for adiposity, lipids, and insulin secretory capacity in outbred rats](https://diabetesjournals.org/diabetes/article-abstract/72/1/135/147723/Genetic-Mapping-of-Multiple-Traits-Identifies)
- Investigator: Leah Solberg Woods, WFU ([R01DK106386](https://reporter.nih.gov/project-details/8941897))
- Prior experience/treatment: Naive, normal diet
- Sex ratio: All male
- Age: 17 weeks
- Tissues: Adipose, Liver

##### Fowler et al. (2023) {#R01EY021200}

- Publication: [Genome-wide association study finds multiple loci associated with intraocular pressure in HS rats](https://doi.org/10.3389/fgene.2022.1029058)
- Investigator: Monica Jablonski, UTHSC ([R01EY021200](https://reporter.nih.gov/project-details/10361394))
- Prior experience/treatment: Behavioral testing including brief nicotine exposure
- Sex ratio: 29 Female, 24 Male
- Tissue: Eye

##### <a id="U01DA044468" href="https://ratgenes.org/research-projects-u01da044468/">U01DA044468</a>: Genomic analysis of avoidance learning in addiction

- Investigator: Tom Jhou, University of Maryland
- Prior experience/treatment: Extreme high and low phenotypes in cocaine-avoidance and punishment resistance
- Sex ratio: 48 Female, 45 Male
- Tissue: Rostromedial tegmental nucleus (RMTg)

##### <a id="U01DA046077" href="https://ratgenes.org/research-projects-u01da046077/">U01DA046077</a>: Identification of Genetic Features of Delay Discounting Using a Heterogeneous Stock Rat Model

- Investigators: Suzanne Mitchell and Robert Hitzemann, OHSU
- Prior experience/treatment: Behavior testing - delay discounting
- Sex ratio: 100 Female, 100 Male
- Tissues: BLA, NAcc2, PL2

##### Cui et al. (2023) {#amyg-heart}

- Publication: [Dominance is common in mammals and is associated with trans-acting gene expression and alternative splicing](https://link.springer.com/article/10.1186/s13059-023-03060-2)
- Investigators: Richard Mott (UCL) and Lusheng Huang (Jiangxi Agricultural University)
- These rats were a subset of the 1,407 rats genotyped in an [earlier genetic study (2013)](https://www.nature.com/articles/ng.2644). The [data descriptor (2014)](https://www.nature.com/articles/sdata201411) describes the cohort, genotypes and phenotypes.
- Prior experience/treatment: Behavioral and physiological phenotyping
- Sex ratio: All male
- Tissues: Amyg, Heart

##### Hong-Le et al. (2026 preprint) {#vmh}

- Preprint: [Identification of novel candidate neural genes for diet-induced obesity in outbred heterogeneous stock rats](https://www.researchsquare.com/article/rs-9695368/v1)
- Investigator: Leah Solberg Woods, WFU ([R01DK120667](https://reporter.nih.gov/project-details/9914686))
- Prior experience/treatment: High-fat or low-fat diet for 12 weeks, metabolic and activity testing
- Sex ratio: 196 Female, 195 Male
- Age: 17 weeks
- Tissue: Ventromedial hypothalamus (VMH)

### Visualizations

- [Expression Heatmap for top expressed genes](/top-expressed/)
- [Expression Heatmap for a query gene list](/query-gene-expression/)
- [xQTL Dashboard](/xqtl-dashboard/)
- [Gene-eQTL Visualizer](/gene-eqtl-visualizer/)

Also try searching for a gene in the toolbar to view its expression and eQTLs.

### Contact {#contact}

For questions or comments related to the data or website, email Daniel Munro at [dmunro@health.ucsd.edu](mailto:dmunro@health.ucsd.edu).

RatGTEx is primarily developed in the labs of [Abraham Palmer at UC San Diego](https://palmerlab.org/) and [Pejman Mohammadi at Seattle Children's Research Institute and University of Washington](https://pejlab.org/).

### Acknowledgments

RatGTEx is produced by the [NIDA Center of Excellence for Genetics, Genomics, and Epigenetics of Substance Use Disorders in Outbred Rats (P30DA060810)](https://ratgenes.org). It is not a project of the GTEx Consortium.

Code for visualizations was adapted from the [GTEx portal viz tools](https://github.com/broadinstitute/gtex-viz), and additional design considerations were inspired by the [GTEx portal](https://gtexportal.org/).

### More info

[RRID:SCR_022145](https://rrid.site/data/record/nlx_144509-1/SCR_022145/resolver)

See also [PhenoGen Informatics](https://phenogen.org), the site for quantitative genetics of the transcriptome.

# Sample quality control

`sample-qc.ipynb` notebook performs genetic quality control of UK Biobank participants. Steps are described below:

1. Remove participants who withdrew from UK Biobank (file downloaded from AMS).

1. Remove outliers for heterozygosity or missing rate [[field 22027](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=22027)].

1. Remove sex chromosome aneuploidy [[field 22019](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=22019)].

1. Remove participants related up to the second degree (kinship > 0.0884, after earlier exclusions), preferably keeping participants:
    - having CYP2D6 genotype data - `results/gemo/cyp2d6/chr22_dragencyp2d6.vcf.gz`,
    - having any prescription - `filtered_prescriptions_with_doses_v5.0.0.ht` in `prescriprions_db` database.
    - [[ukb\_rel.dat](https://biobank.ndph.ox.ac.uk/ukb/refer.cgi?id=531)]

    I didn't find any articles for the best kinship threshold. The default one seems to be 0.0884 (in various software). More stringent criteria could be required for rare variant analysis.
    First-degree relations (parent-child, full siblings) correspond to ~0.25, second-degree relations correspond to ~0.125, etc. It is conventional to use a cutoff of ~0.354 (the geometric mean of 0.5 and 0.25) to screen for monozygotic twins and duplicate samples, ~0.177 to add first-degree relations, etc. [[KING-robust kinship estimator](https://www.cog-genomics.org/plink/2.0/distance)]

1. Annotate with self-reported ethnicity [[field 21000](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=21000)] ([[coding 1001](https://biobank.ndph.ox.ac.uk/showcase/coding.cgi?id=1001)] - I took `i0`, the rest seems to be the copy of `i0` with small exceptions (e.g., 1001 -> 1003 for about 600 participants)). Keep participants with confirmed genetic ethnic grouping (Caucasian, [[field 22006](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=22006)]).

Step to consider but currently **NOT** incorporated

1. Sex chromosome anomalies
   - Declared sex [[field 31](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=31)] different from genetic (371) [[field 22001](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=22001)].

1. Other possibilities for ethnicity include:

    1. Although not tagged as 'Ethnicity', these are essential for refining self-identified heritage:

        1647 - Country of birth (UK/elsewhere): asks where participants were born, triggering follow-up immigration questions.  
        20115 - Country of birth (non-UK origin): interviewer-recorded free-text country for those born outside the UK/ROI, later coded into continents / countries.  
        3659 - Year immigrated to the UK (United Kingdom).  

    Together, 21000 + 1647 / 20115 + 3659 let us construct detailed self-reported ancestry or migrant-generation variables.

    2. 3 Returned ancestry resources (not 'fields' but often requested). These returned tables live outside the main phenotype table, but are the community standard for stratified GWAS or PRS pipelines.

        [[Return 2442](https://biobank.ndph.ox.ac.uk/showcase/dset.cgi?id=2442)] - Pan-UKBB ancestry assignments: provides 21 population labels (EUR, AFR, SAS, EAS, …) derived from 21000, PCs and country-of-birth data.  
        QC files for the White-British subset were released with the genotype data (Bycroft et al. 2018).


## Column descripton:

Sample QC files are in `data/pheno`: `sample_qc.csv` (the most important columns), and `sample_qc_full.csv`.

<dl>
  <dt>eid</dt>
  <dd>participant encoded ID</dd>

  <dt>sample_qc</dt>
  <dd>participant passing quality control (bool)</dd>

  <dt>sample_qc_caucasian</dt>
  <dd>participant passing quality control and in Caucasian genetic ethnic group (bool)</dd>

  <dt>p22006</dt>
  <dd>genetic ethnic grouping</dd>

  <dt>p21000_i0</dt>
  <dd>ethnic background (self-reported, e.g., 1001, 2001, 2003)</dd>

  <dt>p21000_i0_level0</dt>
  <dd>ethnic background level0 (e.g., 1, 2, 3)</dd>

  <dt>p21000_i0_level0_meaning</dt>
  <dd>ethnic background level0 meaning (e.g., 1: White; 2: Mixed; 3: Asian or Asian British)</dd>

  <dt>p21000_i0_level1_meaning</dt>
  <dd>ethnic background meaning (e.g., 1001: British; 1002: Irish; 2001: White and Black Caribbean)</dd>

  <dt>p22006_meaning</dt>
  <dd>genetic ethnic grouping meaning (1: Caucasian, None: other)</dd>

  <dt>withdraws</dt>
  <dd>participants who withdrew from UK Biobank (bool)</dd>

  <dt>cyp2d6_results</dt>
  <dd>participants with CYP2D6 genetic data (bool)</dd>

  <dt>filtered_prescriptions</dt>
  <dd>participants with any prescription (bool)</dd>

  <dt>outliers_missing</dt>
  <dd>indicates samples identified as outliers in heterozygosity and missing rates (bool)</dd>

  <dt>kinship_to_remove</dt>
  <dd>related participants to remove based on maximal independent set</dd>

  <dt>aneuploidy</dt>
  <dd>sex chromosome aneuploidy marker - this indicates samples which were identified as putatively carrying sex chromosome configurations that are not either XX or XY (bool)</dd>
</dl>

## Sources
[MRC-IEU Quality Control](https://data.bris.ac.uk/datasets/1ovaau5sxunp2cv8rcy88688v/UK%20Biobank%20Genetic%20Data_MRC%20IEU%20Quality%20Control%20version%202.pdf)  
[Quality control procedures for Genome-Wide SNP data](https://personal.broadinstitute.org/howrigan/workshop/GWAS_QC_Howrigan_July2020.pdf)  
[gnomAD v4.0](https://gnomad.broadinstitute.org/news/2023-11-gnomad-v4-0/) (they computed pairs of first and second degree related samples)  

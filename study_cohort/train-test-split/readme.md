# Base Cohorts – Train/Test Split

The `base_cohorts_train_test_split.ipynb` notebook filters participants based on sample QC, GP registration, prescription availability, and ancestry, producing cohorts, train and test sets for upcoming analyses.

Cohort generation is based on two key data sources:

- **`sample_qc.csv`** — provides sample-level QC information and ancestry assignments.  
- **Primary Care data (mostly `gp_scripts` table)** — GP dispensed prescription records.

Participants were included in the **base cohort** if they satisfied all of the following:

1. Passed QC (`sample_qc` = True).
2. Identified as unrelated to other participants in cohort (`sample_qc` = True).
3. Belonged to the **predominant Caucasian ancestry** (`sample_qc_caucasian` = True).
4. Had at least one prescription in `gp_scripts` dispensed table.

The dataset was then randomly split into **training (80%)** and **test (20%)** subsets.  
Analogous subsets were also generated for participants with **no GP prescriptions**. 
In both cohorts (wih/without prescriptions) were prepared list of participants of **other ethnicity** (non-Caucasian ancestry).

## Prescriptions Data Statistics

Some statistics were prepared based on `gp_registrations`, `gp_scripts` dispensed tables and our filtered prescriptions (`filtered_prescriptions_v5.0.0.ht`).

| Participants | Count |
|---|---:|
| With GP registration | 228&nbsp;720 |
| With any prescription | 221&nbsp;890 |
| With prescriptions but no GP registration | 2&nbsp;083 |
| With GP registration but no prescriptions | 8&nbsp;913 |
| With filtered prescriptions | 195&nbsp;564 |
| With any prescription but without filtered | 26&nbsp;326 |

## Summary Table

| File | n | Description |
|---|---|---|
| `base_cohort.tsv` | 173&nbsp;575 | Caucasian participants with at least one GP prescription. |
| `train_set.txt` | 138&nbsp;860 | Training subset (80%) of the base cohort. |
| `test_set.txt` | 34&nbsp;715 | Test subset (20%) of the base cohort. |
| `other_ethnicity_cohort.txt` | 35&nbsp;389 | Non-Caucasian participants with at least one GP prescription. |
| `without_gp_prescriptions_cohort.tsv` | 203&nbsp;787 | Caucasian participants without any GP prescriptions. |
| `without_gp_prescriptions_train_set.txt` | 163&nbsp;030 | Training subset (80%) of the no-prescription cohort. |
| `without_gp_prescriptions_test_set.txt` | 40&nbsp;757 | Test subset (20%) of the no-prescription cohort. |
| `without_gp_prescriptions_other_ethnicity_cohort.txt` | 52&nbsp;922 | Non-Caucasian participants without any GP prescriptions. |

## Notes

- Random seed was fixed for reproducible splits.  
- The resulting cohorts are stored in `/data/cohorts/`.

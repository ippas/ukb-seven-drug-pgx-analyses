In this file are described **all** cohorts used in association studies.

All generated lists should be referenced here and formatted as an example.

Example cohort for association studies:

```
#FID    IID
1       1
2       2
3       3
4       4
```
<style>
    .cohort-tree-oryginal {
        background: #f9fafb;
        border: 1px solid #e5e7eb;
        border-radius: 6px;
        padding: 1rem 1.25rem;
        overflow-x: auto;
        font-family: 'JetBrains Mono', 'Fira Code', monospace;
        font-size: 0.9rem;
        line-height: 1.4;
        box-shadow: inset 0 0 4px rgba(0,0,0,0.05);
    }
    .cohort-tree {
        overflow-x: auto;
        font-family: 'JetBrains Mono', 'Fira Code', monospace;
    }
    .cohort-tree pre {
        margin: 0;
        white-space: pre;
        color: #374151;
    }
    .level-0 { color: #1e3a8a; font-weight: 600; } /* navy */
    .level-1 { color: #065f46; } /* green */
    .level-2 { color: #1d4ed8; } /* blue */
    .level-3 { color: #92400e; } /* amber */
    .level-4 { color: #047857; } /* teal */
    .level-5 { color: #6b21a8; } /* purple */
    .level-6 { color: #4b5563; } /* neutral gray */
    </style>

<div class='cohort-tree'><pre>
<span class='level-0'><b>All UKB participants*</b> (n=501&nbsp;946) `sample_qc.csv` `sample_qc_full.csv`</span>
    ├── <span class='level-1'><b>Passed QC*</b> (n=465 673)</span>
    │   ├── <span class='level-2'><b>Caucasian</b> (n=377&nbsp;361) `sample_qc.txt`</span>
    │   │   ├── <span class='level-3'><b>Female</b> (n=202&nbsp;659) `sample_qc_female.txt`</span>
    │   │   ├── <span class='level-3'><b>Male</b> (n=174&nbsp;702) `sample_qc_male.txt`</span>
    │   │   ├── <span class='level-3'><b>With GP prescriptions*</b> (n=173&nbsp;575) `base_cohort.tsv`</span>
    │   │   │   ├── <span class='level-4'><b>Train set</b> (n=138&nbsp;859) `train_set.txt`</span>
    │   │   │   │   ├── <span class='level-5'><b>Female</b> (n=75&nbsp;389) `train_set_female.txt`</span>
    │   │   │   │   └── <span class='level-5'><b>Male</b> (n=63&nbsp;470) `train_set_male.txt`</span>
    │   │   │   └── <span class='level-4'><b>Test set</b> (n=34&nbsp;715) `test_set.txt`</span>
    │   │   └── <span class='level-3'><b>Without GP prescriptions*</b> (n=203&nbsp;787) `without_prescriptions/without_gp_prescriptions_cohort.tsv`</span>
    │   │       ├── <span class='level-4'><b>Train set</b> (n=163&nbsp;030) `without_prescriptions/without_gp_prescriptions_train_set.txt`</span>
    │   │       └── <span class='level-4'><b>Test set</b> (n=40&nbsp;757) `without_prescriptions/without_gp_prescriptions_test_set.txt`</span>
    │   └── <span class='level-2'><b>Other ethnicity*</b> (n=88 311 = 465 673 - 377 362)</span>
    │       ├── <span class='level-3'><b>With GP prescriptions</b> (n=35&nbsp;389) `other_ethnicity_cohort.txt`</span>
    │       └── <span class='level-3'><b>Without GP prescriptions</b> (n=52&nbsp;922) `without_prescriptions/without_gp_prescriptions_other_ethnicity_cohort.txt`</span>
    └── <span class='level-1'><b>Failed QC*</b> (n=36 273 = 501 946 - 465 673)</span>
</pre></div>

\* Notice: Small discrepancies come from the fact that cohort lists
 are updated, but computed QC files aren't for practical reasons.
Cohort lists are without asterisks (\*)
### Other cohort files, which include annotations and are not formatted to be used in pipelines:

| File name | n | Description | code to generate (github) |
| ----------- | ----------- | ----------- | ----------- |
| `sample_qc_full.csv` (`9802d42895b71f9e2a98a462ff62e6bf`) | 501&nbsp;946 | Primary file for sample quality control. It contains all UKB participants with quality control annotations. The `sample_qc` column indicates participants whose samples passed quality control (**n = 465&nbsp;673**), and the `sample_qc_caucasian` column indicates participants who additionally belong to the predominant Caucasian genetic ancestry cluster (**n = 377&nbsp;362**). | `preprocessing/gemo/sample-qc/` |
| `sample_qc.csv` (`2e69e903225220073825d2a7a61c57de`) | 501&nbsp;946 | The same as `sample_qc_full.csv` but contains only three columns without other annotations. | `preprocessing/gemo/sample-qc/` |
| `base_cohort.tsv` (`63654516c74e17ef7c56d9bda2ad5635`) | 173&nbsp;575 | Participants **with any GP prescriptions**, based on `sample_qc.csv` and Primary Care data. Includes individuals who passed QC, have **any** prescriptions in GP data, and are of predominant Caucasian ancestry. The cohort was randomly split into a training set (80%) and a test set (20%). Column names indicate the respective subset. | `preprocessing/pheno/train-test-split/base_cohorts_train_test_split.ipynb` |
| `without_prescriptions/without_gp_prescriptions_cohort.tsv` (`3ccce76e6825615230557eab6bdcd893`) | 203&nbsp;787 | Participants **without any GP prescriptions**, based on `sample_qc.csv` and Primary Care data. Includes individuals who passed QC, have **no** prescriptions in GP data, and are of predominant Caucasian ancestry. The cohort was randomly split into a training set (80%) and a test set (20%). Column names indicate the respective subset. | `preprocessing/pheno/train-test-split/base_cohorts_train_test_split.ipynb` |

### Cohort lists to be used in pipelines:

| File name | n | Description | code to generate (github) |
| ----------- | ----------- | ----------- | ----------- |
| `sample_qc.txt` (`74d65e24fa25df331ea0ba34f673aff7`) | 377&nbsp;361 | Participants whose samples passed quality control and who additionally belong to the predominant Caucasian genetic ancestry cluster | `preprocessing/gemo/sample-qc/` |
| `sample_qc_female.txt` (`39f21dc655086af1a3b7474a621707df`) | 202&nbsp;659 | Same as `sample_qc.txt`, but includes only **female** participants. | `preprocessing/gemo/sample-qc/` |
| `sample_qc_male.txt` (`05bc2141a2250ef461e1be913fdc1a6b`) | 174&nbsp;702 | Same as `sample_qc.txt`, but includes only **male** participants. | `preprocessing/gemo/sample-qc/` |
| `train_set.txt` (`5f85bca2a873f477db14b9fdefe17c14`) | 138&nbsp;859 | Participants randomly assigned to the **training set** (80%) of the `base_cohort.tsv`. | `preprocessing/pheno/train-test-split/base_cohorts_train_test_split.ipynb` |
| `test_set.txt` (`806d74f64dfea9c53d9c07050450f8aa`) | 34&nbsp;715 | Participants randomly assigned to the **test set** (20%) of the `base_cohort.tsv`. | `preprocessing/pheno/train-test-split/base_cohorts_train_test_split.ipynb` |
| `train_set_female.txt` (`3e3d91354c776bd834160297d23d7e98`) | 75&nbsp;389 | Same as `train_set.txt`, but includes only **female** participants. | `preprocessing/gemo/sample-qc/` |
| `train_set_male.txt` (`2e634195c61b69a9809079b661acbbe4`) | 63&nbsp;470 | Same as `train_set.txt`, but includes only **male** participants. | `preprocessing/gemo/sample-qc/` |
| `other_ethnicity_cohort.txt` (`b0663ab0cca33df937fbe00359bb97df`) | 35&nbsp;389 | Participants of **non-Caucasian ancestry**, based on `sample_qc.csv` and Primary Care data. Includes individuals who passed QC, have **at least one GP prescription**, and **do not** belong to the predominant Caucasian ancestry group. | `preprocessing/pheno/train-test-split/base_cohorts_train_test_split.ipynb` |
| `without_prescriptions/without_gp_prescriptions_train_set.txt` (`f2fa6ea40f81e8a06ddf250fbd44f754`) | 163&nbsp;030 | Participants randomly assigned to the **training set** (80%) of the no-prescription cohort `without_prescriptions/without_gp_prescriptions_cohort.tsv`. | `preprocessing/pheno/train-test-split/base_cohorts_train_test_split.ipynb` |
| `without_prescriptions/without_gp_prescriptions_test_set.txt` (`efa8fed2bc5df502b637880983394eb1`) | 40&nbsp;757 | Participants randomly assigned to the **test set** (20%) of the no-prescription cohort `without_prescriptions/without_gp_prescriptions_cohort.tsv`. | `preprocessing/pheno/train-test-split/base_cohorts_train_test_split.ipynb` |
| `without_prescriptions/without_gp_prescriptions_other_ethnicity_cohort.txt` (`662983ab8345b22a38a28cbc9a63aabe`) | 52&nbsp;922 | Participants of **non-Caucasian ancestry** with **no GP prescriptions**, based on `sample_qc.csv` and Primary Care data. Includes individuals who passed QC, have **no prescriptions** in GP data, and **do not** belong to the predominant Caucasian ancestry group. | `preprocessing/pheno/train-test-split/base_cohorts_train_test_split.ipynb` |

# Withdraw log

[14-11-2025] The latest participant withdrawal (of 202) from the Application 879030 dataset was on 30 Sep 2025. (`/data/cohorts/withdraw879030_202_20250930.txt')

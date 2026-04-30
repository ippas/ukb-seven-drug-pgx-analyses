# Feno table - database of phenotypes from assessment centre

---

### Purpose
Thousands of phenotypic data columns are available in the UK Biobank, 
collected through assessment centres and questionnaires. 
The purpose was to select columns containing information 
valuable for further analyses, 
and to preprocess them to obtain clean and well-interpretable data 
ready for actual (linear) analises.

---
**Output** 

Tables `feno_table_final` and `test_feno_table_final` 
saved in database `ukb_assessment_centre_db`.

> **How to check type of column?** It's very simply: all binary columns have type `bool`, 
while continuous - `int` or `float`. No other data types are expected in the output table.

**Metadata**

Overview of information about columns is stored in `fields_metadata.csv`. 
File contains information about:
- baseline characteristic of column: name in UKB (`col_name`), name after adding labels (`col_name_extended`)
ID (`col_id`), encoding ID in UKB (`encoding_id`), status of column in final table (`is_removed`)
- meanings of columns (`title`) also in OHE case (additional info in `ohe_meaning`),
- changes in coding in step `02_values_mapping.ipynb` (`val_mapped`),
- other transformations (`transforms`, with values `ohe`: result of OHE process; 
`time`: dates converted to UNIX timestamp; `avg`: result of taking average from 
multiple measurements in single instance; `drv`: derived manually from original data; `pct`: percentile transformation).


> **Note:** Original UKB columns were named in schema `p<FIELD-ID>_i<INSTANCE-ID>_a<ARRAY-ID>`.
> All transformations have been noted as additional suffixes. At the end of workflow
to the names of columns have been added short descriptions, i.e. `p46_i0__grip_strength_left`. 

Current dictionary of coding (based on `ukb_coding_mapping.json`) is available 
in `mapped_coding_table.json`.

---
# Workflow

### Construction
Process of database construction is proceeded by notebooks `01_...` - `07...`.
Directory `scripts` contains also scripts that generate `fields_metadata.csv` file. In `evaluation` 
we can found scripts for generation of histograms and visualization of correlations.

### Key steps
**1. Collecting raw data into single table**

Data in UK Biobank is stored in multiple `participant_xxxx` tables. 
The case of script `01_raw_database.ipynb` is to localize fields
from manually selected list available as `feno_features.tsv`, 
and save into single table `feno_table_raw`. 

Documentation of selection process is available at: https://docs.google.com/document/d/1SK27ewDv8GbGnWs4OyZ_SoEm1ppTF1166l9-cxvHsiw/edit?usp=drive_link

**2. Mapping values**

The codings in UKB are fairly elaborate. For instance, there are special responses stored as negative integers (e.g. “Do not know”, “Prefer not to answer”, or “Location could not be mapped”), as well as codings that require additional interpretation (e.g. location-related codes). In this step we standardize raw values by applying the following rules:
- binary answers (e.g. yes/no, sex) are mapped to boolean values,
- continuous measurements are mapped to floats,
- discrete categories are mapped to ints,
- non-informative answers (e.g. “Do not know”, “Prefer not to answer”) are mapped to N/A.
- complex answers (e.g. ethnicity) are parsed to data structures (arrays, tuples)

The base coding dictionaries are parsed from the UKB Showcase and saved as `ukb_coding_tables.json`, and then automatically converted into a unified remapping specification in `ukb_codings_mapping.json`. Using this file together with a defined set of manual refinement rules (`manual_mapping_refinements.json`), we apply the actual value mapping to the Hail table from previous step and store the results in the database as `feno_table_val_mapped` table. In parallel, we generate an updated coding dictionary (`mapped_coding_table.json`) that reflects the remapped codings and their assigned answers.

**3. Converting dates to timestamp**

Dates in source tables were stored as strings in the `DD-MM-YYYY` format 
or as integers if containing only the year. In both cases data have been converted into 
**UNIX timestamp** (number of seconds since January 1st, 1970 at UTC).

**4. One Hot Encoding of categorical values**

Based on the list from the `ohe_and_avg_lists.json`, which contains 
a manually defined list of encodings to be One Hot Encoded (due to the lack of linear order),
transformation have been proceeded. Result columns have been added to database with suffix `_ohe`, e.g. `p680_i0_ohe5`.

**5. Taking average**

For columns with the `_a` suffix in original name, have been selected those representing 
multiple measurements of the same variable 
(e.g., repeated blood pressure readings) within a single instance.
For these fields, columns have been transformed by taking average and saved with `_avg` suffix.
List of ids transformed columns is available in the `ohe_and_avg_lists.json`.

**6. Defining custom column describing educational attainment**

At the end, custom column that describes **educational attainment** 
measured in years of education was derived from data. The base is data from field 
`p6138_i0` - *Qualifications*, which were converted to years of education necessary 
to obtain the highest certificate or degree. This column hes been saved as `p6138_edu`. 
Missing data were imputed based on field `p845_i0` - *Age completed full time education*. 
This version is available as `p6138_p845_edu`. 
Full documentation of process: https://docs.google.com/document/d/1ZZlcapwdSAm759dEpjRVGNJJDy3q5PYs008qoElTDho/edit?usp=sharing

List of new columns: `p6138_edu`, `p6138_p845_edu`. 

**7. Coalesce of normalized socjoeconomic scores**
Data from Indices of Multiple Deprivation have been conducted separately in England (IMD), Scotland (SIMD) and Wales (WIMD).
To account for differences in score distributions across countries, selected domains were normalized using percentile transformation prior to merging. The following domains were processed:

- **Education**: `id = 26414 (England), 26431 (Scotland), 26421 (Wales)`
- **Health**: `id = 26413 (England), 26430 (Scotland), 26420 (Wales)`
- **Housing**: `id = 26415 (England), 26432 (Scotland), 26423 (Wales)`
- **Overall IMD**: `id = 26410 (England), 26427 (Scotland), 26426 (Wales)`

After normalization, the values were coalesced across the three country-specific columns into a single variable.  
The resulting column names reflect the source variables, e.g. `p26414_p26431_p26421`.

This step produces the fully preprocessed data table, `feno_table_prefinal` stored in database `ukb_assessment_centre_db`.

**8. Adding labels to column names**

To make analyses clearer, labels have been added to the column names. 
The naming now follows schema below:

- `{column_name}__{label}` 
for non-ohe data,
- `{column_name}__{label}__{ohe_meaning}` for ohe-encoded data.

Result is a final table - `feno_table_final`.

>A test versions of tables were generated in parallel, with results prefixed by `test_`.


### Details

**About UKB source dataset and coding**

A significant challenge in processing the UKB data was handling the codings used in the dataset.
In many fields - both categorical and continuous - with a `encoding_id` different than `0` 
negative numeric values are used to represent special answers, e.g.:
- -1 — Location could not be mapped
- -3 — Do not know
- -7 — Prefer not to answer
such values were finded and mapped to `NA`.

No centrally provided list of original codings was found. Instead, all codings were automatically parsed from the [UKB Showcase](https://biobank.ndph.ox.ac.uk/showcase) and saved as `ukb_coding_tables.json`.


### Evaluation of result data

Data was checked in two ways: 
- by generation of histograms from output table via script `evaluation\histograms.ipnb`. 
To use this script, just specify the name of the table of interest in the "Loading data" section. 
Table cannot contain array or str type columns.
- by correlation data analise (report available [here](https://docs.google.com/document/d/1vExdL4PZHCH6NZTpbgXO4On70omkTJpw5OGBtIJBGkE/edit?usp=sharing)).

---
### Methods
**UKB phenotype dataset from Assessment Centre**

Phenotype data were obtained from the UK Biobank tabular data, 
version v19.1 (March 31, 2025). Tables were processed using Hail version 0.2.116-cd64e0876c94. 

At first, the list of available fields was obtained from the Showcase metadata. 
Variables with fewer than 250,000 participants were excluded. The dataset included manually selected fields (n≈550) 
covering assessment centre visit details, demographics, biological phenotypes (including assay results), 
cognitive and physical measures, psychological questionnaires, socioeconomic and educational variables, 
and basic genetic information. More detailed medical information (i.e. reported drugs or ICD10 diagnoses) 
was excluded and collected in a separate clinical dataset.

To better reflect the linear order or meaning in the data, several codes were remapped 
— in particular, assessment centre codes to geographical coordinates — 
and values such as “prefer not to answer” were marked as missing (NA), 
also in the continuous data. Fields where a linear order could not be established 
were encoded using One-Hot Encoding procedure. 
From fields with multiple measurements have been taken average. To describe educational attainment, 
an additional phenotype (years of education) was created, derived from the highest reported qualification 
and converted via ISCED to the typical duration of study. Missing data (~2% of the dataset) were partially imputed (n = 7,810) 
by subtracting five years—the standard school starting age in the UK—from the reported age of completing full-time education.

# Teiko Technical Assignment

This repository contains my solution for the Teiko technical assignment. The project loads the provided immune cell count data into a SQLite database, calculates cell population frequencies, performs responder/non-responder statistical analysis, runs a requested subset query, and displays the results in an interactive dashboard.

## Repository structure

```text
.
├── cell-count.csv
├── load_data.py
├── analysis_full.py
├── dashboard.py
├── requirements.txt
├── Makefile
├── README.md
└── results/
```

The `results/` directory is created automatically when the analysis pipeline is run.

## How to run the project

All commands should be run from the root directory of the repository.

### 1. Install dependencies

```bash
make setup
```

This installs the Python packages listed in `requirements.txt`.

### 2. Run the full data pipeline

```bash
make pipeline
```

This command runs the full analysis pipeline from start to finish. It:

1. Removes any existing `cell_counts.db` file.
2. Creates a new SQLite database.
3. Loads the data from `cell-count.csv`.
4. Calculates relative cell population frequencies.
5. Performs responder vs. non-responder analysis for miraclib-treated melanoma patients.
6. Generates the statistical analysis table.
7. Generates the boxplot figure.
8. Runs the requested subset query.
9. Saves output files in the `results/` directory.

### 3. Launch the dashboard

```bash
make dashboard
```

The dashboard runs locally on port `8050`.

If running locally, open:

```text
http://127.0.0.1:8050/
```

If running in GitHub Codespaces, open the forwarded port `8050` in the Ports tab.

## Database design

The original CSV contains subject-level metadata, sample-level metadata, and immune cell count measurements. I organized the data into a relational SQLite database with three main tables:

```text
subjects
--------
subject TEXT PRIMARY KEY
project TEXT
condition TEXT
age INTEGER
sex TEXT
treatment TEXT
response TEXT


samples
-------
sample TEXT PRIMARY KEY
subject TEXT
sample_type TEXT
time_from_treatment_start INTEGER

Foreign key:
samples.subject -> subjects.subject


cell_counts
-----------
sample TEXT
cell_type TEXT
cell_count INTEGER

Primary key:
(sample, cell_type)

Foreign key:
cell_counts.sample -> samples.sample
```

The relationship structure is:

```text
subjects
   |
   | one subject has many samples
   v
samples
   |
   | one sample has many cell count measurements
   v
cell_counts
```

Each subject can have multiple samples, and each sample contains immune cell measurements for five cell populations:

```text
b_cell
cd8_t_cell
cd4_t_cell
nk_cell
monocyte
```

The original CSV stores these cell populations as separate columns. I converted them to long format using `pandas.melt`, so each row in `cell_counts` represents one immune cell population measurement from one sample. This makes the downstream analysis easier because the program can group, filter, and plot by cell population without hard-coding a separate calculation for each original CSV column. 

This relational schema is useful when scaling up because any new patient or project-level data can be simply appended to the existing database, which will allow seemless integration with current and new analysis goals.We can also easily convert this a more permanent systems like postgresql for large-scale production analysis.  

## Part 1: Data management

The script `load_data.py` initializes the SQLite database and loads all rows from `cell-count.csv`.

Running:

```bash
python load_data.py
```

creates:

```text
cell_counts.db
```

in the root directory.

The database contains:

```text
subjects
samples
cell_counts
```

## Part 2: Cell population frequencies

The script `analysis_full.py` calculates the relative frequency of each immune cell population in each sample.

For each sample, the program calculates:

```text
total_count = sum of all five cell population counts
percentage = 100 * cell_count / total_count
```

The output table has the columns:

```text
sample
total_count
population
count
percentage
```

This table is saved to:

```text
results/cell_type_frequencies.csv
```

and also written to the SQLite database as:

```text
cell_type_frequencies
```

## Part 3: Responder vs. non-responder analysis

For the statistical analysis, I focused on:

```text
condition = melanoma
treatment = miraclib
sample_type = PBMC
response = yes or no
```

Because each subject can have multiple timepoints, I aggregated across timepoints to make a subject-level table. Each subject contributes one mean frequency value for each immune cell population.

The subject-level response table is saved in the SQLite database as:

```text
miraclib_response_subject_frequencies
```

The program also generates a boxplot comparing responders and non-responders for each immune cell population:

```text
results/miraclib_response_boxplot.png
```

For statistical testing, I used Welch’s t-test to compare responder and non-responder subject-level frequencies for each cell population. I used Welch’s t-test because it compares group means without assuming equal variance between the two groups. I included Shapiro-Wilk test for normality for each population subset, and found that only one sub-population (B cell non-responders), which I determined not to be a high concern given the large sample size (n = 325), and this population did not show a significant difference anyhow.

The statistical results table includes:

```text
population
n_responders
n_nonresponders
mean_frequency_responders
mean_frequency_nonresponders
normality_p_responders
normality_p_nonresponders
welch_t_statistic
p_value
cohen_d
Significant (p < 0.05)
```

This table is saved to:

```text
results/miraclib_response_statistical_tests.csv
```

## Part 4: Data subset query

The final subset query identifies:

```text
melanoma PBMC baseline samples
time_from_treatment_start = 0
treatment = miraclib
```

For this subset, the program reports:

1. How many samples came from each project.
2. How many subjects were responders or non-responders.
3. How many subjects were male or female.

The output is saved to:

```text
results/subset_queries.txt
```

## Dashboard

The dashboard is implemented in `dashboard.py` using Dash and Plotly.

It displays:

1. An interactive boxplot comparing responders and non-responders.
2. The statistical test results.
3. A preview of the cell frequency summary table.
4. The Part 4 subset query results.

The dashboard should be run after the pipeline has generated the database and result files:

```bash
make pipeline
make dashboard
```

## Output files

After running `make pipeline`, the main generated files are:

```text
cell_counts.db
results/cell_type_frequencies.csv
results/miraclib_response_boxplot.png
results/miraclib_response_statistical_tests.csv
results/subset_queries.txt
```

## Notes

The analysis is designed to be run from the repository root. The input file should be named exactly:

```text
cell-count.csv
```

The Makefile is included so the project can be run in GitHub Codespaces using:

```bash
make setup
make pipeline
make dashboard
```




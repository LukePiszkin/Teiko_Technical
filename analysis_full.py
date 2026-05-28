import sqlite3
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
import os

def main():
    ## connect to cell counts database
    conn = sqlite3.connect('cell_counts.db')

    ## make results directory
    os.makedirs('results',exist_ok=True)

    ## Run Part 2 analysis
    build_frequency_summary(conn)

    ## Run Part 3 analysis
    analyze_summary(conn)

    ## Run Part 4 analysis
    subset_query(conn)

    ## Calculate average B cell count at time 0 in melanoma male responders.
    query = """
            SELECT * FROM cell_counts
            JOIN samples USING (sample)
            JOIN subjects USING (subject)"""

    cc = pd.read_sql_query(query, conn)

    average_b_count = cc[
        (cc['condition'] == 'melanoma') &
        (cc['sex'] == 'M') &
        (cc['time_from_treatment_start'] == 0) &
        (cc['response'] == 'yes') &
        (cc['cell_type'] == 'b_cell')]['cell_count'].mean()

    print('Average B cell count in melanoma male responders = ', np.round(average_b_count, 2)) 

    conn.close()

def build_frequency_summary(conn):

    ## Calculate total cell count and population frequencies for each sample.
    ## Outputs summary table as csv and a sql database

    cell_counts = pd.read_sql_query('SELECT * FROM cell_counts',conn)

    cell_counts['total_count'] = cell_counts.groupby('sample')['cell_count'].transform('sum')
    cell_counts['percentage'] = 100 * cell_counts['cell_count']/cell_counts['total_count']

    summary_table = cell_counts[['sample','total_count','cell_type','cell_count','percentage']].rename(columns={'cell_type':'population','cell_count':'count'})
    summary_table.to_sql('cell_type_frequencies',conn,if_exists='replace',index=False)
    summary_table.to_csv('results/cell_type_frequencies.csv',index=False)


def analyze_summary(conn):
    ## filter and analyze summary table for differences in population frequencies for PBMC sample mirablib responders

    ## Join summary table and cell_counts database
    query = """ SELECT * FROM cell_type_frequencies
                JOIN samples USING (sample)
                JOIN subjects USING (subject) """


    analysis_df = pd.read_sql_query(query,conn)

    miraclib_response_df = analysis_df[
        (analysis_df['condition'] == 'melanoma') &
        (analysis_df['treatment'] == 'miraclib') &
        (analysis_df['response'].isin(['yes', 'no'])) &
        (analysis_df['sample_type'] == 'PBMC')]

    ## aggregate time points into single value for each patient
    miraclib_response_df = (
        miraclib_response_df.groupby(['subject', 'condition', 'treatment', 'response', 'population'],
            as_index=False)
        .agg(percentage=('percentage', 'mean'), count=('count', 'mean'),total_count=('total_count', 'mean'),n_samples=('sample', 'nunique')))

    miraclib_response_df.to_sql('miraclib_response_subject_frequencies',conn,if_exists='replace',index=False)

    ## Generate boxplots
    populations = ['b_cell', 'cd4_t_cell', 'cd8_t_cell', 'monocyte', 'nk_cell']

    population_labels = {
        'b_cell': 'B cell',
        'cd4_t_cell': 'CD4 T cell',
        'cd8_t_cell': 'CD8 T cell',
        'monocyte': 'Monocyte',
        'nk_cell': 'NK cell'}

    colors = {
        'no':'#4C72B0',
        'yes': '#DD8452'}

    plt.rcParams.update({
        'font.family': 'DejaVu Serif',
        'font.size': 14,
        'axes.linewidth': 2,
        'xtick.major.width': 2,
        'ytick.major.width': 2,
        'xtick.major.size': 6,
        'ytick.major.size': 6})

    fig, ax = plt.subplots(figsize=(8.5, 5.2))

    boxplot_data = []
    boxplot_positions = []
    boxplot_colors = []

    group_spacing = 1.8
    response_offset = 0.32

    for i, population in enumerate(populations):
        center = i * group_spacing

        no_values = miraclib_response_df[
            (miraclib_response_df['population'] == population) &
            (miraclib_response_df['response'] == 'no')]['percentage']

        yes_values = miraclib_response_df[
            (miraclib_response_df['population'] == population) &
            (miraclib_response_df['response'] == 'yes')]['percentage']

        boxplot_data.append(no_values)
        boxplot_positions.append(center - response_offset)
        boxplot_colors.append(colors['no'])

        boxplot_data.append(yes_values)
        boxplot_positions.append(center + response_offset)
        boxplot_colors.append(colors['yes'])

    box = ax.boxplot(
        boxplot_data,
        positions=boxplot_positions,
        widths=0.52,
        patch_artist=True,
        showfliers=False,
        medianprops={'color': 'black', 'linewidth': 2.2},
        boxprops={'linewidth': 2},
        whiskerprops={'linewidth': 2},
        capprops={'linewidth': 2})
  

    ax.set_xticks([i * group_spacing for i in range(len(populations))])
    ax.set_xticklabels([population_labels[p] for p in populations],rotation=25,ha='right')

    ax.set_ylabel('Cell population frequency (%)')
    ax.set_xlabel('Cell population')
    ax.set_title('PBMC cell frequencies by miraclib response')

    for i, (patch, color) in enumerate(zip(box['boxes'], boxplot_colors)):
        patch.set_facecolor(color)
        patch.set_alpha(0.75)

        if i == 0:
            patch.set_label('Non-responder')
        elif i == 1:
            patch.set_label('Responder')

    ax.bar(0, 0, color=colors['no'], alpha=0.75, label='Non-responder')
    ax.bar(0, 0, color=colors['yes'], alpha=0.75, label='Responder')
    ax.legend(frameon=False, loc='best')

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    ax.set_xlim(min(boxplot_positions) - 0.6,max(boxplot_positions) + 0.6) 

    plt.tight_layout()
    plt.savefig('results/miraclib_response_boxplot.png', dpi=300)
    plt.close()

    ## Welch's t-tests comparing patient frequencies in responders vs non-responders

    stats_rows = []

    for population in sorted(miraclib_response_df['population'].unique()):
        responders = miraclib_response_df[
            (miraclib_response_df['population'] == population) &
            (miraclib_response_df['response'] == 'yes')]['percentage']

        nonresponders = miraclib_response_df[
            (miraclib_response_df['population'] == population) &
            (miraclib_response_df['response'] == 'no')]['percentage']

        n_responders = len(responders)
        n_nonresponders = len(nonresponders)

        mean_responders = responders.mean()
        mean_nonresponders = nonresponders.mean()

        shapiro_responders = stats.shapiro(responders)
        shapiro_nonresponders = stats.shapiro(nonresponders)

        t_test = stats.ttest_ind(
            responders,
            nonresponders,
            equal_var=False)

        sd_responders = responders.std(ddof=1)
        sd_nonresponders = nonresponders.std(ddof=1)

        pooled_sd = np.sqrt(
            ((n_responders - 1) * sd_responders**2 +
             (n_nonresponders - 1) * sd_nonresponders**2) /
            (n_responders + n_nonresponders - 2))

        cohen_d = (mean_responders - mean_nonresponders) / pooled_sd

        stats_rows.append({
            'population': population,
            'n_responders': n_responders,
            'n_nonresponders': n_nonresponders,
            'mean_frequency_responders': mean_responders,
            'mean_frequency_nonresponders': mean_nonresponders,
            'normality_p_responders': shapiro_responders.pvalue,
            'normality_p_nonresponders': shapiro_nonresponders.pvalue,
            'welch_t_statistic': t_test.statistic,
            'p_value': t_test.pvalue,
            'cohen_d': cohen_d,
            'Significant (p < 0.05)': 'Yes' if t_test.pvalue < 0.05 else 'No'})

    statistical_tests = pd.DataFrame(stats_rows)
    statistical_tests.to_csv('results/miraclib_response_statistical_tests.csv',index=False)

def subset_query(conn):

    ## query the mirclib melanoma PBMC baseline samples subset
    query = """
        SELECT *
        FROM samples
        JOIN subjects USING (subject)
        WHERE condition = 'melanoma'
          AND sample_type = 'PBMC'
          AND time_from_treatment_start = 0
          AND treatment = 'miraclib'
          """

    subset = pd.read_sql_query(query, conn)

    samples_by_project = (
        subset
        .groupby('project')['sample']
        .nunique()
        .reset_index(name='n_samples')
    )

    subjects_by_response = (
        subset
        .drop_duplicates('subject')
        .groupby('response')['subject']
        .nunique()
        .reset_index(name='n_subjects')
    )

    subjects_by_sex = (
        subset
        .drop_duplicates('subject')
        .groupby('sex')['subject']
        .nunique()
        .reset_index(name='n_subjects')
    )

    with open('results/subset_queries.txt', 'w') as f:
        f.write('Part 4: Data Subset Analysis\n')
        f.write('\n')
        f.write('Subset: melanoma PBMC baseline samples from miraclib-treated patients\n')
        f.write(f'Total samples: {subset["sample"].nunique()}\n')

        f.write('\nSamples by project\n')
        f.write(samples_by_project.to_string(index=False))
        f.write('\n')

        f.write('\nSubjects by response\n')
        f.write(subjects_by_response.to_string(index=False))
        f.write('\n')

        f.write('\nSubjects by sex\n')
        f.write(subjects_by_sex.to_string(index=False))
        f.write('\n')

if __name__ == '__main__':
    main()
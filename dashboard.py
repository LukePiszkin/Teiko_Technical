import os
import sqlite3

import pandas as pd
import plotly.express as px
from dash import Dash, dcc, html, dash_table, Input, Output


DB_PATH = 'cell_counts.db'
RESULTS_DIR = 'results'


def load_dashboard_data():
    conn = sqlite3.connect(DB_PATH)

    frequency_table = pd.read_sql_query(
        'SELECT * FROM cell_type_frequencies',
        conn
    )

    response_table = pd.read_sql_query(
        'SELECT * FROM miraclib_response_subject_frequencies',
        conn
    )

    conn.close()

    stats_table = pd.read_csv(
        os.path.join(RESULTS_DIR, 'miraclib_response_statistical_tests.csv')
    )

    subset_path = os.path.join(RESULTS_DIR, 'subset_queries.txt')

    with open(subset_path, 'r') as f:
        subset_text = f.read()

    return frequency_table, response_table, stats_table, subset_text


frequency_table, response_table, stats_table, subset_text = load_dashboard_data()

population_labels = {
    'b_cell': 'B cell',
    'cd4_t_cell': 'CD4 T cell',
    'cd8_t_cell': 'CD8 T cell',
    'monocyte': 'Monocyte',
    'nk_cell': 'NK cell'
}

response_labels = {
    'no': 'Non-responder',
    'yes': 'Responder'
}

population_order = ['b_cell', 'cd4_t_cell', 'cd8_t_cell', 'monocyte', 'nk_cell']

response_table['population_label'] = response_table['population'].map(population_labels)
response_table['response_label'] = response_table['response'].map(response_labels)

app = Dash(__name__)

app.layout = html.Div(
    style={
        'fontFamily': 'Arial',
        'margin': '30px',
        'maxWidth': '1200px'
    },
    children=[
        html.H1('Immune Cell Population Analysis'),

        html.P(
            'Dashboard displaying cell population frequencies, miraclib response comparisons, '
            'statistical tests, and subset query results.'
        ),

        html.H2('Responder vs Non-responder Cell Frequencies'),

        html.Label('Cell populations'),
        dcc.Dropdown(
            id='population-dropdown',
            options=[
                {'label': population_labels[p], 'value': p}
                for p in population_order
            ],
            value=population_order,
            multi=True
        ),

        dcc.Graph(id='response-boxplot'),

        html.H2('Statistical Test Results'),

        dash_table.DataTable(
            data=stats_table.round(5).to_dict('records'),
            columns=[
                {'name': col, 'id': col}
                for col in stats_table.columns
            ],
            page_size=10,
            sort_action='native',
            style_table={'overflowX': 'auto'},
            style_cell={
                'textAlign': 'left',
                'padding': '6px',
                'fontFamily': 'Arial',
                'fontSize': '14px'
            },
            style_header={
                'fontWeight': 'bold'
            }
        ),

        html.H2('Cell Frequency Summary Table'),

        dash_table.DataTable(
            data=frequency_table.head(500).round(5).to_dict('records'),
            columns=[
                {'name': col, 'id': col}
                for col in frequency_table.columns
            ],
            page_size=15,
            sort_action='native',
            filter_action='native',
            style_table={'overflowX': 'auto'},
            style_cell={
                'textAlign': 'left',
                'padding': '6px',
                'fontFamily': 'Arial',
                'fontSize': '14px'
            },
            style_header={
                'fontWeight': 'bold'
            }
        ),

        html.P(
            'Showing the first 500 rows of the full cell frequency table. '
            'The complete table is saved in results/cell_type_frequencies.csv.'
        ),

        html.H2('Subset Query Results'),

        html.Pre(
            subset_text,
            style={
                'backgroundColor': '#f7f7f7',
                'padding': '15px',
                'border': '1px solid #ddd',
                'whiteSpace': 'pre-wrap'
            }
        )
    ]
)


@app.callback(
    Output('response-boxplot', 'figure'),
    Input('population-dropdown', 'value')
)
def update_boxplot(selected_populations):
    plot_df = response_table[
        response_table['population'].isin(selected_populations)
    ]

    fig = px.box(
        plot_df,
        x='population_label',
        y='percentage',
        color='response_label',
        category_orders={
            'population_label': [
                population_labels[p]
                for p in population_order
                if p in selected_populations
            ],
            'response_label': ['Non-responder', 'Responder']
        },
        labels={
            'population_label': 'Cell population',
            'percentage': 'Cell population frequency (%)',
            'response_label': 'Response'
        },
        title='PBMC cell frequencies by miraclib response'
    )

    fig.update_layout(
        boxmode='group',
        template='simple_white',
        font=dict(size=14),
        title_font=dict(size=20),
        legend_title_text='Response'
    )

    fig.update_xaxes(tickangle=25)
    fig.update_traces(marker_opacity=0.7)

    return fig


if __name__ == '__main__':
    app.run(host='0.0.0.0', port=8050, debug=False)
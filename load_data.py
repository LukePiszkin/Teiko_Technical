import sqlite3
import pandas as pd


def main():
    ## read in raw data using pandas
    df = pd.read_csv('cell-count.csv')

    ## make new sqlite connection
    conn = sqlite3.connect('cell_counts.db')

    ## create schema
    cur = conn.cursor()
    conn.execute("PRAGMA foreign_keys = ON")

    cur.execute("""
        CREATE TABLE subjects (
            subject TEXT PRIMARY KEY,
            project TEXT,
            condition TEXT,
            age INTEGER,
            sex TEXT,
            treatment TEXT,
            response TEXT)
                """)
    
    cur.execute("""
        CREATE TABLE samples (
            sample TEXT PRIMARY KEY,
            subject TEXT,
            sample_type TEXT, 
            time_from_treatment_start INTEGER,
            FOREIGN KEY (subject) REFERENCES subjects(subject))
                """)

    cur.execute("""
        CREATE TABLE cell_counts (
            sample TEXT,
            cell_type TEXT,
            cell_count INTEGER,
            PRIMARY KEY (sample, cell_type),
            FOREIGN KEY (sample) REFERENCES samples(sample))
        """)

    ## Populate tables with dataframe
    subjects = df[['subject','project','condition','age','sex','treatment','response']].drop_duplicates()
    subjects.to_sql('subjects',conn,if_exists='append', index=False)

    samples = df[['sample','subject','sample_type','time_from_treatment_start']].drop_duplicates()
    samples.to_sql('samples',conn,if_exists='append',index=False)

    # populate cell_type counts in long format
    cell_type_columns = ['b_cell','cd8_t_cell','cd4_t_cell','nk_cell','monocyte']
    cell_counts = df.melt(id_vars=['sample'],value_vars=cell_type_columns,var_name='cell_type',value_name='cell_count')
    cell_counts.to_sql('cell_counts',conn,if_exists='append',index=False)

    conn.commit()
    conn.close()

if __name__ == '__main__':
    main()
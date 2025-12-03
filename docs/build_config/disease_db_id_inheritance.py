import pandas as pd
import sys


def main():
    db_file = sys.argv[1]
    out_file = sys.argv[2]
    df = pd.read_excel(db_file, dtype=str)
    null_id = df.loc[df['entry ID'].isna()]
    null_inheritance = df.loc[df['Inheritance'].isna()]
    if not null_id.empty:
        print(null_id)
        raise ValueError('entry ID is null')
    if not null_inheritance.empty:
        print(null_inheritance)
        raise ValueError('Inheritance is null')
    _df = df[['entry ID', 'Inheritance']].copy()
    _df.drop_duplicates(inplace=True)
    _df.sort_values(by=['entry ID'], inplace=True)
    _df.groupby('entry ID').agg({'Inheritance': ';'.join}).reset_index().to_csv(out_file, index=False, sep='\t', header=False)


if __name__ == '__main__':
    main()

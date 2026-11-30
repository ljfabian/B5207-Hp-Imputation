import pandas as pd
import fps


def main():

    pcr = pd.read_csv(fps.pcrfp)
    pcr.dropna(subset=['hp'], inplace=True)
    pcr = pcr[~(pcr['hp'].isin(['?', 'fail']))]

    # map to dosage values
    mapping = {
        '1_1': 0.0,
        '1_2': 1.0,
        '2_2': 2.0
        }
    
    pcr['hp_dsg'] = [mapping[i] for i in pcr.hp]
    
    imp = pd.read_csv(fps.impfp, sep='\t',
                      header=None, names=['ID', 'GT', 'DS'])

    # sum DS fields for hp2a and hp2b from the bcftools output
    imp['ID'] = imp['ID'].str.split('_').str[0]
    imp['DS-list']= imp['DS'].str.split(',')
    imp['hp2_ds'] = imp['DS-list'].apply(lambda l: float(l[2]) + float(l[3]))

    
    df = pd.merge(pcr, 
                  imp, 
                  left_on='alnqlet',
                  right_on='ID',
                  how='inner')

    # filter out samples for exclusion
    # drop wocs
    with open(fps.woc_filepath, 'r') as f:
        wocs = [i.strip() for i in f]
    df = df[~(df['alnqlet'].isin(wocs))]
    print(len(df), 'after filtering out wocs')

    with open(fps.excl_list,'r') as f:
        rltds = [i.split(' ')[0] for i in f]
    df = df[~(df['alnqlet'].isin(rltds))]
    print(len(df), 'after filtering out rltds')

    correlation = df['hp_dsg'].corr(df['hp2_ds'], method='pearson')
    print(correlation)



if __name__=='__main__':
    main()

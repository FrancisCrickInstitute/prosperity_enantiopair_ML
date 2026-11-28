import os
import json
import pickle
from pprint import pprint
import argparse

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem import Descriptors3D
from rdkit.Chem import AllChem


DEFAULT_MODEL_FPATH = os.path.join(os.path.dirname(__file__), "models", "alldata-allconc-randomforest__model.pkl")
DEFAULT_METADATA_FPATH = os.path.join(os.path.dirname(__file__), "models", "alldata-allconc-randomforest__metadata.json")


def load_eval_data(eval_data_fpath):
    # get extension (csv/xls/xlsx supported)
    _, ext = os.path.splitext(eval_data_fpath)

    # load eval data file
    if ext == '.csv':
        df_eval_data = pd.read_csv(eval_data_fpath)
    elif ext in ['.xls', '.xlsx']:
        df_eval_data = pd.read_excel(eval_data_fpath)
    else:
        raise ValueError(f"Unsupported file extension {ext} from {eval_data_fpath}")

    # handle categorical features
    cat_prop_name = 'Amide_SMARTS_fine'
    amide_smarts_options = [
        'chloroacetamide_secondary_aliphatic_hindered_benzylic', 'chloroacetamide_tertiary_aliphatic_non-hindered_cyclic',
        'chloroacetamide_secondary_aliphatic_hindered', 'chloroacetamide_aromatic', 'chloroacetamide_secondary_aliphatic_non-hindered',
        'chloroacetamide_tertiary_aliphatic_hindered_cyclic'
    ]
    if cat_prop_name in df_eval_data.columns:
        for prop in amide_smarts_options:
            df_eval_data[f'{cat_prop_name} => {prop}'] = 0
            df_eval_data.loc[df_eval_data[cat_prop_name] == prop, f'{cat_prop_name} => {prop}'] = 1
        df_eval_data = df_eval_data.drop(cat_prop_name, axis=1)
    if 'Amide_SMARTS_coarse' in df_eval_data.columns:
        df_eval_data['Amide_SMARTS_coarse'] = (df_eval_data['Amide_SMARTS_coarse'] == 'secondary').astype(int)

    return df_eval_data


def verify_features(expected_features, df_eval_data):
    # check expected features are present
    missing_features = set(expected_features) - set(df_eval_data.columns)
    if len(missing_features) > 0:
        raise ValueError(f"Missing expected features: {missing_features}")


def add_rdkit_features(df_properties):
    df_properties = df_properties.copy()
    mollogp = []
    molmr = []
    tpsa = []
    csp3 = []
    npr1 = []
    npr2 = []
    pbf = []

    for i, (r, row) in enumerate(df_properties.iterrows()):
        mol = Chem.MolFromSmiles(row['SMILES'])
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol)

        mollogp.append(Descriptors.MolLogP(mol))
        molmr.append(Descriptors.MolMR(mol))
        tpsa.append(Descriptors.TPSA(mol))
        csp3.append(Descriptors.FractionCSP3(mol))
        npr1.append(Descriptors3D.NPR1(mol))
        npr2.append(Descriptors3D.NPR2(mol))
        pbf.append(Descriptors3D.PBF(mol))

    # df_properties['MolLogP'] = mollogp
    df_properties['MolMR'] = molmr
    # df_properties['TPSA_rdkit'] = tpsa
    # df_properties['FractionCSP3'] = csp3
    df_properties['NPR1'] = npr1
    df_properties['NPR2'] = npr2
    df_properties['PBF'] = pbf

    return df_properties


def load_metadata(metadata_fpath):
    with open(metadata_fpath, 'r') as f:
        metadata = json.load(f)

    x_train_mean = metadata['x_train_mean']
    x_train_std = metadata['x_train_std']
    features = metadata['features']

    return x_train_mean, x_train_std, features


def get_evaluation_results(df_eval_data, model, features, x_train_mean, x_train_std):
    # use first column in input file as the id
    out = df_eval_data.loc[:, df_eval_data.columns[:1]]
    out['predictions'] = 0.0

    for r, row in df_eval_data.iterrows():
        x_row = row[features]
        x_row = (x_row - x_train_mean) / x_train_std
        x_row = x_row.values.reshape(1, -1)

        y_pred = model.predict(x_row)
        out.loc[r, 'predictions'] = y_pred[0]

    return out


def main(eval_data_fpath, model_fpath, metadata_fpath):
    print("Loading data...", end='')
    # load metadata
    x_train_mean, x_train_std, features = load_metadata(metadata_fpath)

    # load model
    with open(model_fpath, 'rb') as f:
        model = pickle.load(f)

    # load data
    df_eval_data = load_eval_data(eval_data_fpath)
    df_eval_data = add_rdkit_features(df_eval_data)
    print("DONE")

    # check features
    verify_features(features, df_eval_data)

    # eval model on data
    print("Evaluating model on data...", end='')
    results = get_evaluation_results(df_eval_data, model, features, x_train_mean, x_train_std)
    print("DONE")
    output_folder = os.path.dirname(eval_data_fpath)
    eval_name, _ = os.path.splitext(eval_data_fpath)
    output_fpath = os.path.join(output_folder, f"results__{os.path.basename(eval_name)}.csv")
    # save results
    print(f"Saving results to {output_fpath}...", end='')
    results.to_csv(output_fpath, index=False)


if __name__ == '__main__':
    # extract arguments for main()
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '--eval_data_fpath',
        type=str,
        required=True,
        help='Path to evaluation data file (csv/xls/xlsx supported)',
    )
    parser.add_argument(
        '--model_fpath',
        type=str,
        default=DEFAULT_MODEL_FPATH,
        help='Path to saved model file (pickle)',
    )
    parser.add_argument(
        '--metadata_fpath',
        type=str,
        default=DEFAULT_METADATA_FPATH,
        help='Path to saved metadata file (json)',
    )
    args = parser.parse_args()

    print("Parsed arguments, running main()...")
    main(
        # os.path.join(os.path.dirname(__file__), "example", "test_data.xlsx"),
        args.eval_data_fpath,
        args.model_fpath,
        args.metadata_fpath,
    )


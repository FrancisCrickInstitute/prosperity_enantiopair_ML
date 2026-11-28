# Simplified Enantiopair Performance Prediction Evaluation Scripts

This script runs the selected promiscuity or stereoselectivity prediction model on a specified dataset and evaluates its performance.

For each row in the input file, the first column is used as the ID for purposes of the output file.

### Setup and usage

To install the required python libraries run:
``` pip install -r requirements.txt ```

usage: python predict_enantiopair_perform_simplified.py [-h] --eval_data_fpath EVAL_DATA_FPATH [--model_fpath MODEL_FPATH] [--metadata_fpath METADATA_FPATH]

`eval_data_fpath`: Path to the evaluation data file (CSV format).

`model_fpath`: Path to the promiscuity/stereoselectivity model file. If not provided, a default model will be used.

`metadata_fpath`: Path to the metadata file (CSV format) containing information needed by the model.

Available models:
  - (Promiscuity default) `simplified-prom-gen1-randomforest`: Random forest trained on 1st generation enantiopair library data.
  - (Stereoselectivity default) `simplified-selectivity-gen1-randomforest`: Random forest trained on 1st generation enantiopair library data.

Supported categorical variables:
  - Amide_SMARTS_fine
  - Amide_SMARTS_coarse

### Input data

Excel file containing the evaluation data (molecular descriptors for virtual ClAc enantiopair library) used to predict enantiopair promiscuity & stereoselectivity are availble in the /data folder:
  - input features for ENANTIOPAIR promiscuity & stereoselectivity prediction: 'data_virtual_lib_extrapolation.xlsx'


# Python-modelling

_Description of ML models contained in this folder_:
  - The notebook implements four distinct models:
      (i) multi-variate linear regression (MVLR) with lasso regularization
      (ii) multi-variate linear regression (MVLR) with ridge regularization
      (iii) random forest
      (iv) tabular prior-data fitted network (TabPFN).
  - Notebook 1) fragment_prom_modelling.ipynb:
      - Prediction of ClAc fragment promiscuity for combined data from 1st and 2nd generation libraries across multiple concentrations.
      - Notebook contains modelling performed using either
          (i) a single, common train/test split, or
          (ii) 25 independent resampling’s of the test set split. The entire training and evaluation procedure was repeated to ensure robustness to dataset partitioning. Performance metrics were averaged across these runs.
      - Shapley value scores and corresponding beeswarm plots are generated for each model for the single, common train/test split models

### Setup and usage

To install the required python libraries run:
``` pip install -r requirements.txt ```

To use Jupyter notebooks, the Excel input files should be in a /data directory one directory up from the scripts.

Excel files containing the ClAc enantiopair molecular descriptor input features and labels used for modelling are availble in the /data folder:
  - input features for FRAGMENT promiscuity modelling: '1st_2nd Gen ClAc enantiopairs - features v4.xlsx'
  - data labels for FRAGMENT promiscuity modelling: 'general_promiscuity_input.xlsx'

# Python-modelling

_Description of ML models contained in this folder_:
  - The notebook implements four distinct models:
      (i) multi-variate linear regression (MVLR) with lasso regularization
      (ii) MVLR with ridge regularization
      (iii) random forest
      (iv) tabular prior-data fitted network (TabPFN).
  - 1) fragment_prom_modelling
      - Prediction of ClAc fragment promiscuity for combined data from 1st and 2nd generation libraries across multiple concentrations.
      - Notebook contains modelling performed using either
          (i) a single, common train/test split, or
          (ii) 25 independent resampling’s of the test set split. The entire training and evaluation procedure was repeated to ensure robustness to dataset partitioning. Performance metrics were averaged across these runs.
      - Shapley value scores and corresponding beeswarm plots are generated for each model for the single, common train/test split models
      - A jupyter notebook (.ipynb) has been uploaded as well as a record of the session used to generate values/data reported in the associated paper (.html)

### Setup and usage

To install the required python libraries run:
``` pip install -r requirements.txt ```

To use Jupyter notebooks, the Excel input files should be in a /data directory one directory up from the scripts.

Excel files containing the ClAc enantiopair molecular descriptor input features and labels used for modelling are availble in the /data folder:
  - input features for simplified ENANTIOPAIR promiscuity & stereoselectivity modelling: '1st_2nd Gen ClAc enantiopairs - features_simplified.xlsx'
  - data labels for simplified ENANTIOPAIR promiscuity & stereoselectivity modelling: '1st_2nd Gen ClAc enantiopairs - to predict v2.xlsx'

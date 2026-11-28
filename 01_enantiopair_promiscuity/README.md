# Python-modelling

_Description of ML models contained in this folder_:
  - Each notebook implements four distinct models:
      (i) multi-variate linear regression (MVLR) with lasso regularization
      (ii) MVLR with ridge regularization
      (iii) random forest
      (iv) tabular prior-data fitted network (TabPFN).
  - 1) enantiopair_prom_modelling:
      - Prediction of enantiopair promiscuity using a single, common train/test split for each model implementation for the same task:
          (i) 1st generation library data alone - _initial model_
          (ii) 2nd generation library data alone
          (iii) prediction of 2nd generation promiscuity from 1st generation data
          (iv) combined 1st and 2nd generation data - _combined model_
      - Shapley value scores and corresponding beeswarm plots are generated for each model
      - A jupyter notebook (.ipynb) has been uploaded as well as a record of the session used to generate values/data reported in the associated paper (.html)
  - 2) enantiopair_prom_multisplits:
     - To ensure robustness to dataset partitioning, the entire training and evaluation procedure was repeated across 25 independent resampling’s of the test set. Performance metrics were averaged across these runs. This was done for the following input data combinations modelled in notebook 1) 
          (i) 1st generation library data alone - _initial model_
          (ii) 2nd generation library data alone
          (iii) combined 1st and 2nd generation data - _combined model_
       - A jupyter notebook (.ipynb) has been uploaded as well as a record of the session used to generate values/data reported in the associated paper (.html)

### Setup and usage

To install the required python libraries run:
``` pip install -r requirements.txt ```

To use Jupyter notebooks, the Excel input files should be in a /data directory one directory up from the scripts.

Excel files containing the ClAc enantiopair molecular descriptor input features and labels used for modelling are availble in the /data folder:
  - input features for ENANTIOPAIR promiscuity modelling: '1st_2nd Gen ClAc enantiopairs - features v3.xlsx'
  - data labels for ENANTIOPAIR promiscuity modelling: '1st_2nd Gen ClAc enantiopairs - to predict v2.xlsx'

**Python-modelling**

_Description of ML models contained in this folder_:
  - Each notebook implements four distinct models:
      (i) multi-variate linear regression (MVLR) with lasso regularization
      (ii) multi-variate linear regression (MVLR) with ridge regularization
      (iii) random forest
      (iv) tabular prior-data fitted network (TabPFN).
  - Notebook 1) enantiopair_prom_modelling.ipynb:
      - Prediction of enantiopair promiscuity using a single, common train/test split for several different input data combinations:
          (i) 1st generation library data alone - _initial model_
          (ii) 2nd generation library data alone
          (iii) prediction of 2nd generation promiscuity from 1st generation data
          (iv) combined 1st and 2nd generation data - _combined model_
      - Shapley value scores and corresponding beeswarm plots are generated for each model
  - Notebook 2) enantiopair_prom_multisplits.ipynb:
     - To ensure robustness to dataset partitioning, the entire training and evaluation procedure was repeated across 25 independent resampling’s of the test set. Performance metrics were averaged across these runs. This was replicated for the same input data combinations as notebook 1) 
          (i) 1st generation library data - _initial model_
          (ii) prediction of 2nd generation promiscuity from 1st generation data
          (iii) combined 1st and 2nd generation data - _combined model_

To use: Jupyter notebooks, the Excel input files should be in a /data directory one directory up from the scripts.

Excel files containing the ClAc enantiopair molecular descriptor input features and labels used for modelling are availble in the /data folder:
  - input features for ENANTIOPAIR promiscuity modelling: '1st_2nd Gen ClAc enantiopairs - features v3.xlsx'
  - data labels for ENANTIOPAIR promiscuity modelling: '1st_2nd Gen ClAc enantiopairs - to predict v2.xlsx'

      - Prediction of enantiopair promiscuity using a single, common train/test split for several different input data combinations:
          (i) 1st generation library data alone - _initial model_
          (ii) 2nd generation library data alone
          (iii) prediction of 2nd generation promiscuity from 1st generation data
          (iv) combined 1st and 2nd generation data - _combined model_
      - Shapley value scores and corresponding beeswarm plots are generated for each model
  - Notebook 2) enantiopair_stereo_multisplits.ipynb:
     - To ensure robustness to dataset partitioning, the entire training and evaluation procedure was repeated across 25 independent resampling’s of the test set. Performance metrics were averaged across these runs. This done for the following input data combinations modelled in notebook 1) 
          (i) 1st generation library data alone - _initial model_
          (ii) 2nd generation library data alone
          (iii) combined 1st and 2nd generation data - _combined model_

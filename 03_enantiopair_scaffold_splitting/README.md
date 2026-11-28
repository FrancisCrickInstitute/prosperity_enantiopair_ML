# Python-modelling

_Description of ML models contained in this folder_:
  - The notebook implements three distinct models:
      (i) multi-variate linear regression (MVLR) with lasso regularization
      (ii) MVLR with ridge regularization
      (iii) random forest.
  - 1) enantiopair_scaffold_split_modelling:
      - Prediction of both enantiopair (i) promiscuity and (ii) stereoselectivity. To ensure robustness to dataset partitioning, the entire training and evaluation procedure was repeated across 25 independent resampling’s of the test set. Performance metrics were averaged across these runs. The following input data combinations were modelled:
          (i) 1st generation library data alone - _initial model_
          (iv) combined 1st and 2nd generation data - _combined model_

### Setup and usage

To install the required python libraries run:
``` pip install -r requirements.txt ```

To use Jupyter notebooks, the Excel input file directories need to be manually specified.

Excel files containing the ClAc enantiopair molecular descriptor input features and labels used for modelling are availble in the /data folder:
  - input features for ENANTIOPAIR promiscuity modelling: '1st_2nd Gen ClAc enantiopairs - features v3.xlsx'
  - data labels for ENANTIOPAIR promiscuity modelling: '1st_2nd Gen ClAc enantiopairs - to predict v2.xlsx'

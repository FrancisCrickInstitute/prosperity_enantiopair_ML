# Data sources for python ML models

Files containing compound molecular descriptors used as input features for ML models:
  1) input for ENANTIOPAIR promiscuity and stereoselectivity modelling (standard (01-02) and scaffold_splits (03)): '1st_2nd Gen ClAc enantiopairs - features v3.xlsx'
  2) input for simplified ENANTIOPAIR promiscuity and stereoselectivity modelling (04): '1st_2nd Gen ClAc enantiopairs - features_simplified.xlsx'
  3) input for FRAGMENT promiscuity modelling: '1st_2nd Gen ClAc enantiopairs - features v4.xlsx'

Files containing compound labels (experimentally determined promiscuity and stereoselectivity values) for ML models:
  1) labels for ENANTIOPAIR promiscuity and stereoselectivity modelling (standard (01-02), scaffold_splits (03), and simplified models (04)): '1st_2nd Gen ClAc enantiopairs - to predict v2.xlsx'
  2) labels for FRAGMENT promiscuity modelling: 'fragment_promiscuity_to_predict.xlsx'

File containing molecular descriptors for virtual ClAc enantiopair library prepared from Enamine catalogue as input features for predicition of their promiscuity and stereoselectivity using the random forest model trained on 1st generation enantiopair library data:
  1) input for ENANTIOPAIR promiscuity and stereoselectivity prediction: 'data_virtual_lib_extrapolation.csv'

File containing molecular descriptors for literature compounds used as input features for predicition of their promiscuity using the random forest model trained on all ClAc fragment data:
  1) input for FRAGMENT promiscuity prediction: 'data_lit_extrapolation.xlsx'

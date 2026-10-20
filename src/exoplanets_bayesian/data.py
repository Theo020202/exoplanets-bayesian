"""Loading and selecting the planet sample.

Intended contents:
- read the Wolfgang, Rogers & Ford (2016) RV sample (VizieR J/ApJ/825/19) from data/raw/
- apply the selection: observed radius 1-4 R_earth, keep negative mass estimates,
  drop entries with only upper limits
- write the final 42-planet table to data/processed/
"""

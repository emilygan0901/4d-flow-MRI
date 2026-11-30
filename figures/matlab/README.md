# MATLAB validation figures

MATLAB versions of the three validation figures, in the same colours as the Python figures.

1. `python figures/matlab/export_csv.py` (from the repository root) writes the result tables in `tables/`.
   They hold only phantom, synthetic and public CC BY 4.0 results, no study data.
2. In MATLAB, `cd figures/matlab` and run
   - `Figure_phantom_validation`, digital phantom results
   - `Figure_clinical_agreement`, agreement with Circle cvi42
   - `Figure_synthetic_recovery`, synthetic feature recovery

Each script saves a 300 dpi PNG and a vector PDF to `figures/` with the suffix `_matlab`.
No toolboxes are needed, and the scripts also run in GNU Octave 8+.
Shared style lives in `fig_colors.m`, `style_axes.m` and `panel_label.m`.

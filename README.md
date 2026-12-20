# Discrimination indices for β-thalassaemia trait and iron–HbA2 association: Iraqi and Indian HPLC cohorts

Analysis code for the manuscript *"Transportability of Red Cell Discrimination Indices and the Association of Serum Iron with Hemoglobin A2 in β-Thalassemia Trait Screening: An External Validation in HPLC-Characterized Iraqi and Indian Cohorts"* (Saeed SM, Khalah SA, Gaiz AA; submitted to the Iraqi Journal of Hematology).

## What it does
- Cleans the Ibn Al-Baladi (Baghdad) dataset with pre-specified plausibility rules and defines β-thalassaemia trait as HbA2 ≥ 3.5%.
- Restricts the West Bengal dataset to "Normal" vs "Beta Thalassaemia carrier".
- Computes classical discrimination indices (Mentzer, Srivastava, England–Fraser, Ehsani, Sirdah, Shine–Lal, Green–King, RDWI, MCV, MCH) and the Basrah Score (Mahmood et al., 2025; both printed MCH signs, standardisation reconstructed from its Table 2).
- Reports AUC with 1,000-sample bootstrap 95% CIs and sensitivity/specificity at published cut-offs, in microcytic (MCV < 80 fL) and all subjects.
- Describes the serum iron–HbA2 association in the Iraqi cohort (Spearman, partial on MCV, HbA2 bands, iron tertiles).

## Reproduce
```bash
pip install -r requirements.txt
# put the data files in place: see data/README.md
python scripts/iq_audit.py data/iraq/thalassimia.xlsx          # data-quality audit
python scripts/analysis.py data/iraq/thalassimia.xlsx "data/india/HPLC data.csv" results
python scripts/figs.py results data/iraq/thalassimia.xlsx
python scripts/tables.py data/iraq/thalassimia.xlsx "data/india/HPLC data.csv" results   # Tables 1-2 with counts and Wilson CIs
```
Outputs in `results/`: `index_performance.csv`, `iron_hba2.json`, `cohort_summary.json`, Figures 1–2. Bootstrap seed = 42.

## Licence
Code: MIT. The datasets keep their own licences (see `data/README.md`).

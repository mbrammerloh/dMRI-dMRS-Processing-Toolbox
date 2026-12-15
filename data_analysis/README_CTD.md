# CTD cohort — dMRS analysis (status 2026-12-15)

Rat model of creatine transporter deficiency (CTD; SLC6A8, X-linked): KI males, HTZ females, WT of both sexes.
Data, results and the full report live on the data drive:
`/media/localadmin/DATA/data/CTD/results/sex_matched_2026-12-14/REPORT.md` (figures, CSVs, per-rat tables).

## Conclusion: the study is strongly underpowered
- **No genotype effect survives correction for multiple comparisons.**
- The best result is Gln DKI D at Δ = 125 ms in P30 males: KI > WT, all 6 KI above all 5 WT, Hedges g = 2.5,
  raw p = 0.0043 (the smallest possible at 6 vs 5).
  - Exact-permutation family-wise p (Westfall-Young min-P) is 0.13 over all 126 tests and over the 63 male tests.
  - It is 0.08 within DKI alone and 0.054 within sphere+sticks alone.
  - The same contrast is absent at Δ = 46/250 ms and in the females.
- **With 5–6 rats per group and sex, the design cannot confirm any effect.** Even a perfect separation only reaches
  family-wise p ≈ 0.13.
- **Unfortunately this is unlikely to have a quick fix: much more data would be required.** Reanalysis choices (other
  test families, one model only, excluding flagged rats) do not change the conclusion.
  - A single pre-registered test (Gln DKI D at 125 ms, KI vs WT males, Mann-Whitney, α = 0.05, 80 % power) needs
    about 9–14 males per group for a realistic effect size g = 1.2–1.5, plus 15–20 % for unusable scans. That is
    roughly 25–30 new males.
  - Repeating the full 63-test screen needs 21–30 per group.
  - The observed g = 2.5 (95 % CI about 0.9–4.1) is inflated, being the best of 126 tests.
  - Females (HTZ vs WT) showed no effect, so their sample size cannot be estimated from these data.
- P10 cannot be tested at all (WT♂ n = 1, no WT♀ with dMRS).

## Design used
- **Classification:**
  - 2025 rats: `other_folders/Data_Pauline/Recap_infos_rats.xlsx` (SORTED, exact columns "Resultat genotypage CTD/sexe").
  - 2026 rats: `Recap_infos_rats_MAI2026.xlsx` ("Spectrum-based genotyping" + M/F; not genotyped yet).
- **Ages:** "Age MRI", with P8–P11 → P10 and P28–P32 → P30.
- **Comparisons:** P10 and P30 separately; ♂ KI vs WT♂ and ♀ HTZ vs WT♀.
- **P30 n:** WT♂ 5, KI 6, WT♀ 4, HTZ 6.
- **Models:** DKI (D, K per Δ = 46/125/250 ms, b ≤ 15 ms/µm²) and sphere + sticks (f_s, r, D_intra, joint over Δ, all b).
- **Statistics:**
  - Mann-Whitney U and Hedges g.
  - BH-FDR per heatmap row (as in the template figures) and globally.
  - Exact permutation family-wise p per sex, over all tests, and per model.
- **Scan-list fixes** are applied in `main_dMRS_ctd.py` (`scan_list_overrides`, `scan_list_additions`), which write
  `ScanList_CTD_analysis.xlsx`; `ScanList_CTD.xlsx` is never edited.
  - sub-01: series picked from the method files.
  - sub-18 (rat 1911): SPECIAL rows added.
  - sub-30 (rat 1971): new subject.
  - sub-19: setup scan E30 removed.

## Scripts
| script | does |
|---|---|
| `main_dMRS_ctd.py` | Step1 preprocessing (FID-A + LCModel) for `subj_to_preprocess`, Step2 fitting (DKI, sphere+sticks) for `subj_to_fit` |
| `GroupStats_dMRS_CTD.py` | classification, statistics incl. permutation test, figures `00_design_cohorte`, `01_heatmap_genotype_par_sexe_P30`, `08_top_effets` |
| `power_dMRS_CTD.py` | sample-size simulation for a prospective study (`power_sample_size.csv`) |

Run from this folder with the toolbox environment, e.g.
`OMP_NUM_THREADS=1 python data_analysis/GroupStats_dMRS_CTD.py`. The refit of all rats takes a few minutes; Step1
takes about 10 min per rat.

## Open items
- Raw data of rats 1782, 1783 (HTZ♀ P8) and 1968 (WT♂ P30) are not on disk; they are the only scanned rats missing.
- The 2026 genotypes are spectrum-based until genotyping is done.
- Fit bounds: sphere+sticks f_s of Tau is at its lower bound in 20/21 P30 rats, and DKI K is at 0 in some rats.

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Main script to analyse dMRS data

Last changed Jan 2025
@author: Rita, Malte
"""

import os
import matplotlib.pyplot as plt
import json
from dmri_dmrs_toolbox.dmrs.Step1_preproc import Step1_preproc
from dmri_dmrs_toolbox.dmrs.Step2_fitting import Step2_fitting
from pathlib import Path
import numpy as np
import pandas as pd

plt.close('all');
os.system('clear')
os.system('cls')

########################## SCRIPT CONFIGURATION (EDIT AS APPPROPRIATE) ##########################

#### DATA PATH AND SUBJECTS ####
subj_list = [f'sub-{i:02d}' for i in [1] + list(np.arange(3,31))]    # sub-02 (rat 1784) has no dMRS, only a DTI test
subj_to_preprocess = ['sub-18', 'sub-30']   # Step1 (FID-A + LCModel) only for these (None = all); the others are preprocessed already
subj_to_fit        = None                   # Step2 (model fitting) for these (None = all of subj_list)

# Corrections to ScanList_CTD.xlsx, applied to a copy (ScanList_CTD_analysis.xlsx) so the original sheet stays untouched.
# Each entry: (subject, scanNo of the SPECIAL row or None for all SPECIAL rows, column, new value). Added 2026-12-10:
# sub-19: the 'analyse' column was empty, so the subject was never processed. Its TM 41 series listed scan 30, which is
#         the 1-repetition setup scan (metHippo_111125, no TM/b in the name); the diffusion series is E31-E37, as in
#         the other rats (checked against ACQ_scan_name in the raw data).
scan_list_overrides = [
    ('sub-19', None,                      'analyse', 'y'),
    ('sub-19', '30,31,32,33,34,35,36,37', 'scanNo',  '31,32,33,34,35,36,37'),
    ('sub-01', None,                      'analyse', 'n'),  # placeholder row without TM, replaced by the rows below
]

# SPECIAL rows missing from ScanList_CTD.xlsx: (subject, TM, scanNo, coil_type, template subject, extra columns); the
# other columns are copied from the template subject's first row (SPECIAL row if it has one). Added 2026-12-10:
# sub-01 (rat 1777, first P9 session, protocol still being set up): series chosen from MixingTime/Bvalue in the method
#         files, since several scans are clones with stale names. One scan per b (0.4, 1.5, 4, 8, 15, 22, 30 ms/um2).
#         TM 41 and 120: the b0.4 scan (41, 32) was acquired before the re-shim (E51), the other b after it.
#         TM 245: the complete later series E67-E73 (same shim); the earlier E22-E29/E42 series is not used. E33 (a
#         duplicate b30 at TM 120) is not used. Same mouse cryocoil as sub-03..07.
# Added 2026-12-14 (series from MixingTime/Bvalue in the method files; setup scans with 1 repetition and MM scans not used):
# sub-18 (rat 1911, HTZ F, P30): complete dSPECIAL session, but the scan list had no SPECIAL rows.
# sub-30 (rat 1971, KI M, P30, scanned 2026-06-25): not in the scan list at all (Recap_infos_rats_MAI2026.xlsx).
sub30 = {'study_name': 'sub-30', 'other_name_tag': 1971, 'sex': 'M', 'group': 'KI', 'sessNo': 1,
         'raw_data_folder': '20260625_085016_20260504_Rat_CTD_P30_1903_20260625_Rat_CTD_P30_1971_1_6'}
scan_list_additions = [
    ('sub-01',  41, '41,58,59,60,61,62,63', 'mouse', 'sub-01', {}),
    ('sub-01', 120, '32,52,53,54,55,56,57', 'mouse', 'sub-01', {}),
    ('sub-01', 245, '67,68,69,70,71,72,73', 'mouse', 'sub-01', {}),
    ('sub-18',  41, '54,55,56,57,58,59,60', 'rat',   'sub-18', {}),
    ('sub-18', 120, '46,47,48,49,50',       'rat',   'sub-18', {}),
    ('sub-18', 245, '38,39,40,41,42',       'rat',   'sub-18', {}),
    ('sub-30',  41, '42,43,44,45,46,47,48', 'rat',   'sub-28', sub30),
    ('sub-30', 120, '52,53,54,55,56',       'rat',   'sub-28', sub30),
    ('sub-30', 245, '34,35,36,37,38',       'rat',   'sub-28', sub30),
]

cfg                         = {}
cfg['subj_list']            = subj_list
cfg['data_path']            = "/media/localadmin/DATA/data/CTD/"          # path to where the data from the cohort is
cfg['prep_foldername']      = 'preprocessed'    # name of the preprocessed folder (keep 'preprocessed' as default)
cfg['analysis_foldername']  = 'analysis'        # name of the analysis folder (keep 'analysis' as default)
cfg['common_folder']        = "/home/localadmin/Software/dMRI-dMRS-Processing-Toolbox/common/"  # path to the common folder with files needed throught the pipeline
cfg['scan_list_name']       = 'ScanList_CTD.xlsx'   # name of the excel file containing the metadata of the cohort

#### SCAN LIST WITH OVERRIDES ####
scan_list = pd.read_excel(os.path.join(cfg['data_path'], cfg['scan_list_name']))
for subj, scan_no, column, value in scan_list_overrides:
    mask = (scan_list['study_name'] == subj) & (scan_list['acqType'] == 'SPECIAL')
    if scan_no is not None:
        mask &= scan_list['scanNo'].astype(str) == scan_no
    assert mask.any(), f'scan-list override matches no row: {subj} {scan_no} {column}'
    scan_list[column] = scan_list[column].astype(object)
    scan_list.loc[mask, column] = value
for subj, tm, scan_no, coil_type, template_subj, extra in scan_list_additions:
    rows = scan_list[scan_list['study_name'] == template_subj]
    special = rows[rows['acqType'] == 'SPECIAL']
    template = (special if len(special) else rows).iloc[[0]].copy()
    template[['study_name', 'acqType', 'TM', 'scanNo', 'coil_type', 'dMRS_acq_type', 'analyse']] = \
        [subj, 'SPECIAL', tm, scan_no, coil_type, 'metab', 'y']
    for column, value in extra.items():
        template[column] = value
    scan_list = pd.concat([scan_list, template], ignore_index=True)
cfg['scan_list_name']       = 'ScanList_CTD_analysis.xlsx'
scan_list.to_excel(os.path.join(cfg['data_path'], cfg['scan_list_name']), index=False)

#### DMRS PREPROCESSING CONFIG ####
cfg['basis_set'] = os.path.join(cfg['common_folder'], 'mrs_basis_sets',
                                'Basis_Set_dSPECIAL_differentTM')  # path to where the basis set are
cfg['models'] = ["dki", "sphere_stick"]  # models used for fitting (2026-12-14: only DKI and sphere + sticks)
cfg['metabolites'] = ['NAA+NAAG', 'Glu', 'Ins', 'GPC+PCho', 'Cr+PCr', 'Tau', 'Gln']  # metabolites for analysis
cfg['redo_processing'] = 0  # 1 to remove previous file and redo all processing (Step1); 0 to process only missing TMs
cfg['outlier_detection'] = 1      # 1 = detect & remove b-decay outliers per metabolite before fitting; 0 = off
cfg['outlier_k_sigma']   = 3.0    # CRLB multiplier for the outlier threshold
cfg['outlier_rel_tol']   = 0.05   # relative floor for the outlier threshold (fraction of the b0 signal)

#### SOFTWARES ####
cfg['toolboxes']            = "/home/localadmin/Software/"                              # path to where some toolboxes from matlab are (including MPPCA and tMPPCA)
cfg['LC_model_path']             = os.path.join(cfg['toolboxes'], 'LCModel','binaries','linux')  # path to LC model executable
cfg['MATLAB_Runtime']       = "/home/localadmin/Software/Matlab_runtime/R2025a" # path to MATLAB_Runtime. It needs to be R2025a: https://ch.mathworks.com/products/compiler/matlab-runtime.html

#### SAVE CONFIG FILE ####
with open(cfg['data_path'] + '/.config_mrs.json', 'w') as f:
    json.dump(cfg, f)

#### STEP 1. Process and quantify bruker data
Step1_preproc(dict(cfg, subj_list=subj_to_preprocess or subj_list))

#### STEP 2. Fitting of data
Step2_fitting(dict(cfg, subj_list=subj_to_fit or subj_list))

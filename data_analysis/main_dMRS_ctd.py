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
subj_list = [f'sub-{i:02d}' for i in list(np.arange(3,30))]    # list of subjects to analyse [8,10,11,12,14,15]]#
subj_to_process = ['sub-19']    # subjects that Step1/Step2 are run on now (None = all of subj_list); the others are fitted already

# Corrections to ScanList_CTD.xlsx, applied to a copy (ScanList_CTD_analysis.xlsx) so the original sheet stays untouched.
# Each entry: (subject, scanNo of the SPECIAL row or None for all SPECIAL rows, column, new value). Added 2026-12-10:
# sub-19: the 'analyse' column was empty, so the subject was never processed. Its TM 41 series listed scan 30, which is
#         the 1-repetition setup scan (metHippo_111125, no TM/b in the name); the diffusion series is E31-E37, as in
#         the other rats (checked against ACQ_scan_name in the raw data).
scan_list_overrides = [
    ('sub-19', None,                      'analyse', 'y'),
    ('sub-19', '30,31,32,33,34,35,36,37', 'scanNo',  '31,32,33,34,35,36,37'),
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
cfg['scan_list_name']       = 'ScanList_CTD_analysis.xlsx'
scan_list.to_excel(os.path.join(cfg['data_path'], cfg['scan_list_name']), index=False)

#### DMRS PREPROCESSING CONFIG ####
cfg['basis_set'] = os.path.join(cfg['common_folder'], 'mrs_basis_sets',
                                'Basis_Set_dSPECIAL_differentTM')  # path to where the basis set are
cfg['models'] = ["dti", "stick", "dki", "cylinder", "cylinder_sphere", "sphere_stick"]  # models used for fitting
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

cfg_run = dict(cfg)
if subj_to_process is not None:
    cfg_run['subj_list'] = subj_to_process

#### STEP 1. Process and quantify bruker data
Step1_preproc(cfg_run)

#### STEP 2. Fitting of data
Step2_fitting(cfg_run)

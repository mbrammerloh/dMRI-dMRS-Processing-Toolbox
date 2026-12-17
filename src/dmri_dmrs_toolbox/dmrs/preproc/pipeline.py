"""Python replacement of the compiled MATLAB app `processing_dmrs_matlab` (toolbox commit 6838f04)."""

import os

from .bruker import create_study
from .lcmodel import quantify
from .preprocess import preprocess


def processing_dmrs(input_path, output_path, scan_ids, coil_type, basis_set, lcm_path, job0=1, qc_plots=True,
                    run_lcmodel=True, combine_shots_first=False, alignment='fida', lcmodel_shift_max=None):
    """Same arguments and output tree as processing_dmrs_matlab: for each scan, stage a (raw/), stage b
    (processed/, processed/sum/) and stage c (raw/*.RAW, quantified/*.CONTROL, LCModel outputs).
    alignment='phase_ml' and lcmodel_shift_max (ppm) are alternatives to the compiled app (defaults reproduce it)."""
    input_path = os.fspath(input_path)
    output_path = os.fspath(output_path)
    for scan_id in scan_ids:
        print(f'\n Processing dataset: {os.path.basename(input_path.rstrip("/"))}\n Scan number       : {scan_id}')
        print('[1/3] Importing Bruker data')
        create_study(input_path, output_path, scan_id, coil_type)
        print('[2/3] Preprocessing data')
        preprocess(output_path, scan_id, phi=5.6, job0=job0, qc_plots=qc_plots,
                   combine_shots_first=combine_shots_first, alignment=alignment)
        print('[3/3] Quantifying spectra with LCModel')
        quantify(output_path, scan_id, basis_set, lcm_path, run_lcmodel=run_lcmodel, shift_max=lcmodel_shift_max)
        print(f' Finished scan {scan_id}')

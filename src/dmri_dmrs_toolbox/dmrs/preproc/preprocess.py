"""Stage b: FID-A frequency/phase alignment, outlier removal and on/off summation.

Port of b_Preprocessing_FidA_9p4T_EM_MB.m (compiled app of toolbox commit 6838f04) for job0 = 0 (ser/fid data)
and job0 = 1 (rawdata.job0, what Step1_preproc uses), plus the "combine ON and OFF first" variant of
b_Preprocessing_FidA_9p4T_EM3.m (combshot1stOn = 1)."""

import glob
import math
import os

import numpy as np

from .bruker import save_study
from .fida import (convert_study_job0, matlab_squeeze, op_align_averages_fd_jm_conj, op_align_averages_phase_ml,
                   op_rmbadaverages_jm, sum_rows_sequential)
from .matlab_compat import colon

LB_ALL = 10
SPECTRAL_REG_INF = 0.5   # ppm
SPECTRAL_REG_SUP = 4.3   # ppm
OUTLIER_NSD = 1.5            # separate ON / OFF outlier removal (MATLAB app)
OUTLIER_NSD_COMBINED = 2.0   # outlier removal on ON+OFF pair sums (EM3 `thresholdout`)


class MatlabPlotError(RuntimeError):
    """The compiled app crashes in its QC plot (MATLAB:samelen) for single-repetition scans, after the processed
    and summed .mat files were written, so stage c never runs. Reproduced deliberately."""


def _load(path):
    from scipy.io import loadmat
    from scipy.io.matlab import mat_struct

    def conv(x):
        if isinstance(x, mat_struct):
            return {k: conv(getattr(x, k)) for k in x._fieldnames}
        if isinstance(x, np.ndarray) and x.dtype == object and x.size == 1:
            return conv(x.item())
        if isinstance(x, np.ndarray) and x.dtype.kind == 'U':
            return ''.join(x.ravel())
        return x
    return conv(loadmat(path, squeeze_me=False, struct_as_record=False, chars_as_strings=True)['study'])


def _lb(fida, factor):
    out = fida.copy()
    out.fids = fida.fids * factor[:, None]
    out.specs = np.fft.fftshift(np.fft.fft(out.fids.T, axis=1), axes=1).T
    return out


def preprocess(folder_results, expnb, phi=5.6, job0=1, qc_plots=True, fit_info=None, combine_shots_first=False,
               outlier_nsd_combined=OUTLIER_NSD_COMBINED, alignment='fida'):
    """Stage b for one scan. Writes processed/*_processed.mat and processed/sum/SUM_*_processed.mat.

    combine_shots_first=False: compiled MATLAB app (ON and OFF aligned and cleaned separately, then summed).
    combine_shots_first=True: EM3 variant (ON+OFF summed first, pair sums aligned and cleaned, 2-SD threshold).
    alignment='fida': FID-A frequency + phase fit per shot (compiled MATLAB app). alignment='phase_ml': phase only,
    closed-form ML (op_align_averages_phase_ml); narrower lines at high b, see COMBINATION_STRATEGIES.md."""
    if alignment not in ('fida', 'phase_ml'):
        raise ValueError(f"alignment must be 'fida' or 'phase_ml', got {alignment!r}")
    folder_results = str(folder_results)
    if job0 == 0:
        pattern = '*ser.mat'
    elif job0 == 1:
        pattern = '*rawdatajob0.mat'
    elif job0 == 2:
        raise NotImplementedError('job0=2 is half-finished in the MATLAB code and is not ported')
    else:
        raise ValueError(f'job0 must be 0 or 1, got {job0!r}')
    raw_dir = os.path.join(folder_results, 'raw')
    filelist = sorted(os.path.basename(p) for p in glob.glob(os.path.join(raw_dir, pattern)))
    filelist = [f for f in filelist if f'_{expnb}_' in f]
    proc_dir = os.path.join(folder_results, 'processed')
    os.makedirs(proc_dir, exist_ok=True)

    for name in filelist:
        study = _load(os.path.join(raw_dir, name))
        out0a = convert_study_job0(study, True, use_job0=(job0 == 1))
        out0b = convert_study_job0(study, False, use_job0=(job0 == 1))
        dw = out0a.dwelltime
        tt = colon(0, dw, dw * (out0a.n - 1))
        lb_on = np.exp(-tt * math.pi * LB_ALL)
        lb_off = np.exp(tt * math.pi * LB_ALL)
        out0alb, out0blb = _lb(out0a, lb_on), _lb(out0b, lb_on)

        if combine_shots_first:
            # b_Preprocessing_FidA_9p4T_EM3 with combshot1stOn=1 (E. Mougel, 19.03.2026): sum ON and OFF of each
            # pair first, then align and reject outliers on the pair sums. EM3 computes this result (fidmocor_c)
            # but saves the separately processed fidmocor; the intended fidmocor_c is used here.
            out0c = out0b.copy()
            out0c.fids = out0a.fids + out0b.fids
            fc = [] if fit_info is not None else None
            align = op_align_averages_fd_jm_conj if alignment == 'fida' else op_align_averages_phase_ml
            out1clb, fsc, phsc = align(_lb(out0c, lb_on), 4.7 + SPECTRAL_REG_INF,
                                                              4.7 + SPECTRAL_REG_SUP, 0.5, 'y', fit_info=fc)
            if fit_info is not None:
                fit_info.update(c=fc)
            out1c = _lb(out1clb, lb_off)
            out2c, metricc, bad_c = op_rmbadaverages_jm(out1c, outlier_nsd_combined, 'f')
            bad = set(bad_c.ravel().astype(int))
            fidc = out1c.fids.T
            keep = [k for k in range(fidc.shape[0]) if (k + 1) not in bad]
            fidmocor = np.conj(fidc[keep])
            study['fidaprocess'] = dict(phsc=phsc, fsc=fsc, metricc=metricc, badAveragesc=bad_c)
            K = fidmocor.shape[0]
            study['params']['nt'] = float(K * 2)      # EM3: raw nt - 2*len(badAveragesc) = 2*K
            study['multiplicity'] = float(K)
            for f in ('apodparam1', 'apodparam2', 'phasecorr0', 'phasecorr1'):
                study['process'][f] = np.zeros((1, K))
            study['data'] = dict(real=fidmocor.real[:, None, :].copy(), imag=fidmocor.imag[:, None, :].copy())
            save_study(os.path.join(proc_dir, name[:-4] + '_processed.mat'), study)
            continue

        fa = [] if fit_info is not None else None
        fb = [] if fit_info is not None else None
        align = op_align_averages_fd_jm_conj if alignment == 'fida' else op_align_averages_phase_ml
        out1alb, fsa, phsa = align(out0alb, 4.7 + SPECTRAL_REG_INF, 4.7 + SPECTRAL_REG_SUP, 0.5, 'y', fit_info=fa)
        out1blb, fsb, phsb = align(out0blb, 4.7 + SPECTRAL_REG_INF, 4.7 + SPECTRAL_REG_SUP, 0.5, 'y', fit_info=fb)
        if fit_info is not None:
            fit_info.update(a=fa, b=fb)
        out1a, out1b = _lb(out1alb, lb_off), _lb(out1blb, lb_off)

        out2a, metrica, bad_a = op_rmbadaverages_jm(out1a, OUTLIER_NSD, 'f')
        out2b, metricb, bad_b = op_rmbadaverages_jm(out1b, OUTLIER_NSD, 'f')

        # combine on/off: pair k = on_k + off_k, dropped if either is an outlier
        fida, fidb = out1a.fids.T, out1b.fids.T
        fid2sum = fida + fidb
        bad = set(bad_a.ravel().astype(int)) | set(bad_b.ravel().astype(int))
        keep = [k for k in range(fida.shape[0]) if (k + 1) not in bad]
        fidmocor = np.conj(fid2sum[keep])

        study['fidaprocess'] = dict(phsa=phsa, fsa=fsa, metrica=metrica, badAveragesa=bad_a,
                                    phsb=phsb, fsb=fsb, metricb=metricb, badAveragesb=bad_b)
        K = fidmocor.shape[0]
        study['params']['nt'] = float(K * 2)
        study['multiplicity'] = float(K)
        for f in ('apodparam1', 'apodparam2', 'phasecorr0', 'phasecorr1'):
            study['process'][f] = np.zeros((1, K))
        study['data'] = dict(real=fidmocor.real[:, None, :].copy(), imag=fidmocor.imag[:, None, :].copy())
        save_study(os.path.join(proc_dir, name[:-4] + '_processed.mat'), study)

        if qc_plots:
            _plot_steps(out0a, out0b, out0alb, out0blb, out1alb, out1blb, out2a, out2b, bad_a, bad_b, expnb,
                        os.path.join(raw_dir, f'Bruker_{expnb}.png'))

    # STEP 2: sum
    sum_dir = os.path.join(proc_dir, 'sum')
    for name in filelist:
        study = _load(os.path.join(proc_dir, name[:-4] + '_processed.mat'))
        fidmocor = matlab_squeeze(study['data']['real']) + 1j * matlab_squeeze(study['data']['imag'])
        sumfid = sum_rows_sequential(fidmocor) if fidmocor.shape[0] > 1 else np.sum(fidmocor)
        npts = int(float(np.ravel(study['np'])[0]) / 2)
        real = np.zeros((1, 1, npts))
        imag = np.zeros((1, 1, npts))
        real[0, 0, :] = np.real(sumfid)
        imag[0, 0, :] = np.imag(sumfid)
        study['data'] = dict(real=real, imag=imag)
        study['multiplicity'] = 1.0
        study['process'].update(lsfid=0.0, apodparam1=0.0, apodparam2=0.0, phasecorr0=0.0, phasecorr1=0.0,
                                B0=np.zeros((1, npts)))
        os.makedirs(sum_dir, exist_ok=True)
        save_study(os.path.join(sum_dir, 'SUM_' + name[:-4] + '_processed.mat'), study)

        raw_study = _load(os.path.join(raw_dir, name))
        n_ser = np.asarray(raw_study['data']['real']).shape[0]
        if n_ser == 1:
            raise MatlabPlotError(f'scan {expnb}: single-repetition ser/fid data; the compiled app stops here '
                                  '(plot length mismatch) before LCModel')
        if qc_plots:
            _plot_sum(study, raw_study, sumfid, phi,
                      os.path.join(sum_dir, 'SUM_' + name[:-4] + '_processed.png'))
    return filelist


def _ppm_axis(study):
    sfrq = float(np.ravel(study['resfreq'])[0])
    sw = float(np.ravel(study['spectralwidth'])[0])
    npts = int(float(np.ravel(study['np'])[0]) / 2)
    fmax = 1 / (2 * (1 / sw))
    f_vec = colon(-fmax, 2 * fmax / (npts - 1), fmax)
    return (-f_vec + 4.7 * sfrq) / sfrq


def _plot_sum(study, raw_study, sumfid, phi, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    nt = float(np.ravel(study['params']['nt'])[0])
    ppm = _ppm_axis(study)
    ftcorr = np.fft.fftshift(np.fft.fft(sumfid * np.exp(-1j * phi) / nt))
    fidini = matlab_squeeze(raw_study['data']['real']) + 1j * matlab_squeeze(raw_study['data']['imag'])
    s = sum_rows_sequential(fidini) / nt
    s = np.concatenate([s[76:], np.zeros(76)])
    ftini = np.fft.fftshift(np.fft.fft(s * np.exp(-1j * phi)))
    fig, ax = plt.subplots(figsize=(4, 3))
    ax.plot(ppm, ftcorr.real, label='Corrected')
    ax.plot(ppm, ftini.real, label='Original')
    ax.invert_xaxis()
    ax.set_xlabel('δ [ppm]')
    ax.legend(frameon=False, loc='lower right')
    fig.savefig(path, dpi=100)
    plt.close(fig)


def _plot_steps(out0a, out0b, out0alb, out0blb, out1alb, out1blb, out2a, out2b, bad_a, bad_b, expnb, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 4, figsize=(16, 3))
    panels = [((out0a, out0b), 'raw'), ((out0alb, out0blb), f'Linebroadening {LB_ALL}Hz'),
              ((out1alb, out1blb), 'Spectral alignment'), ((out2a, out2b), 'Outlier removal')]
    for ax, ((a, b), title) in zip(axs, panels):
        ax.plot(np.real(a.specs), lw=0.3)
        ax.plot(np.real(b.specs), lw=0.3)
        ax.set_title(f'E{expnb} - {title}')
    axs[-1].text(0.02, 0.02, 'bad: ' + ' '.join(str(int(x)) for x in np.r_[bad_a.ravel(), bad_b.ravel()]),
                 transform=axs[-1].transAxes, fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=80)
    plt.close(fig)

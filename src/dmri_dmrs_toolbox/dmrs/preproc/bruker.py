"""Stage a: Bruker raw data -> MATLAB-style `study` structure.

Port of a_Create_study_Bruker_RatCryo_9p4T_EM_MB.m (compiled app of toolbox commit 6838f04). The header parser
copies the MATLAB character scanner literally (same start offsets and stop characters), and arithmetic is done
in the same order as in MATLAB, so that the saved arrays are bit-identical. Behaviour of the compiled app on
Linux is reproduced, including its quirks (see QUIRKS.md).
"""

import math
import os
import re
from datetime import datetime

import numpy as np
from scipy.io import savemat

from . import fdlibm
from .matlab_compat import colon, round_half_away, str2double, strsplit

# (Bruker key, study field, numerical, array) in the order of the MATLAB script.
_PARAMS = [
    ('PVM_SpecAcquisitionTime=', 'acq_time', True, False),
    ('##$PVM_SpecSWH=( 1 )', 'spectralwidth', True, False),
    ('##$Method=', 'sequence', False, False),
    ('##$PVM_SpecMatrix=( 1 )', 'np', True, False),
    ('##$PVM_Nucleus1Enum=', 'nucleus', False, False),
    ('##$PVM_FrqRef=( 8 )\n', 'resfreq', True, False),
    ('##$PVM_FrqWorkOffsetPpm=( 8 )\n', 'ppm_ref', True, False),
    ('##$PVM_RepetitionTime=', 'tr', True, False),
    ('##$PVM_RgValue=', 'gain', True, False),
    ('##$PVM_VoxArrSize=( 1, 3 )\n', 'voxs', False, True),
    ('##$PVM_EncSpectroscopy=', 'acqtype', False, False),
    ('PVM_NRepetitions=', 'nrep', True, False),
    ('PVM_NAverages=', 'nav', True, False),
    ('PVM_EchoTime=', 'te', True, False),
    ('Bvalue=', 'bvalue', True, True),
    ('DiffusionTime=', 'dtime', True, True),
    ('##$PVM_ArrayPhase=( {n} )\n', 'rxarrayphases', True, True),
    ('##$PVM_EncChanScaling=( {n} )\n', 'scalingloops', True, True),
]

COIL_ELEMENTS = {'rat': 4, 'mouse': 2}


def _read_text(path):
    # 1 byte = 1 char, like MATLAB fileread on ASCII headers
    with open(path, 'rb') as f:
        return f.read().decode('latin-1')


def _scan_array(text, s):
    """MATLAB: param=text(s); while text(s+k+1)~='#', param=[param text(s+k)]; k=k+1; end (0-based here)."""
    k = 1
    while text[s + k + 1] != '#':
        k += 1
    return text[s:s + k]


def _scan_scalar(text, s, stops='# $\n'):
    """MATLAB: while text(s+k)~=['#',' ','$',newline] -> stop at the first of these characters."""
    k = 1
    while text[s + k] not in stops:
        k += 1
    return text[s:s + k]


def parse_method(text, coil_elements):
    """Parameter fields of `study` exactly as the MATLAB scanner produces them (missing keys are skipped)."""
    out = {}
    for key, field, numerical, array in _PARAMS:
        key = key.format(n=coil_elements)
        idx = text.find(key)
        if idx < 0:
            continue
        s = idx + len(key)
        if array:
            param = strsplit(_scan_array(text, s))
        else:
            param = _scan_scalar(text, s)
        if numerical:
            param = str2double(param)
        out[field] = param
    return out


def _scan_array_value(text, key):
    idx = text.find(key)
    s = idx + len(key)
    return strsplit(_scan_array(text, s))


def read_grpdly(scan_dir):
    acqus = os.path.join(scan_dir, 'acqus')
    if os.path.isfile(acqus):
        text = _read_text(acqus)
        return str2double(_scan_array(text, text.index('##$GRPDLY= ') + len('##$GRPDLY= ')))
    acqp = os.path.join(scan_dir, 'acqp')
    if os.path.isfile(acqp):
        text = _read_text(acqp)
        return str2double(_scan_array_value(text, '##$ACQ_RxFilterInfo=( 2 )\n(')[0])
    raise FileNotFoundError(f'neither acqus nor acqp in {scan_dir} (MATLAB: grpdly undefined)')


def read_adc_overflow(scan_dir):
    text = _read_text(os.path.join(scan_dir, 'acqp'))
    key = '##$ACQ_adc_overflow=( 2 )\n'
    if text.find(key) < 0:
        return 'No'
    ov = _scan_array_value(text, key)
    return 'Yes' if (ov[0] == 'Yes' or ov[1] == 'Yes') else 'No'


def _read_ser_buffer(folder_exp, expnb):
    """Branch order of the MATLAB code. On Linux the `\\ser` test never succeeds (backslash path)."""
    base = folder_exp + str(expnb)
    if os.path.isfile(base + '\\ser'):            # never true on Linux, kept for fidelity
        return np.fromfile(base + '/ser', dtype='<i4').astype(float)
    if os.path.isfile(base + '/fid'):
        return np.fromfile(base + '/fid', dtype='<i4').astype(float)
    if os.path.isfile(base + '/pv2tsdata/1/ser'):
        return np.fromfile(base + '/pv2tsdata/1/ser', dtype='<f8')
    if os.path.isfile(base + '/pv2tsdata/1/fid'):
        # MATLAB opens '/pv2tsdata/1fid' (missing slash) -> fopen fails -> function returns without saving
        if not os.path.isfile(base + '/pv2tsdata/1fid'):
            raise FileNotFoundError('MATLAB opens pv2tsdata/1fid (sic) here and gives up; reproduced')
        return np.fromfile(base + '/pv2tsdata/1fid', dtype='<f8')
    if os.path.isfile(base + '/pdata/1/fid_proc.64'):
        return np.fromfile(base + '/pdata/1/fid_proc.64', dtype='<f8')
    raise FileNotFoundError(f'no ser/fid data found for scan {expnb} in {folder_exp}')


def study_date(folder_exp):
    tok = re.search(r'\d{8}_\d{6}', folder_exp)
    if tok is None:
        # MATLAB: datetime('') -> NaT -> date(1:10) index error at line 269
        raise ValueError(f'no yyyyMMdd_HHmmss token in {folder_exp!r}; the MATLAB code fails here too')
    return datetime.strptime(tok.group(0), '%Y%m%d_%H%M%S').strftime('%Y-%m-%d %H:%M:%S')


def create_study(folder_exp, folder_results, expnb, coil_type, save=True):
    """Stage a. Returns (study_ser, study_job0) as nested dicts and saves raw/*.mat like MATLAB."""
    folder_results = str(folder_results)
    folder_exp = str(folder_exp)
    if not folder_results.endswith('/'):
        folder_results += '/'
    if not folder_exp.endswith('/'):
        folder_exp += '/'
    coil_elements = COIL_ELEMENTS.get(coil_type)
    if coil_elements is None:
        raise ValueError(f"coil_type must be 'rat' or 'mouse' (MATLAB: coil_elements undefined), got {coil_type!r}")
    scan_dir = folder_exp + str(expnb)

    study = {'path': scan_dir}
    method = _read_text(scan_dir + '/method')
    date = study_date(folder_exp)
    study['time'] = date
    timeacq = 'data'
    study.update(parse_method(method, coil_elements))

    study['acq_time'] = study['acq_time'] * 10 ** -3
    study['np'] = study['np'] * 2
    study['tr'] = study['tr'] / 1000
    if study['acqtype'] == 'Yes':
        study['acqtype'] = 'MRS'
    else:
        print("can't open this type of data")
    study['format'] = 'Matlab'
    params = {'sfrq': study['resfreq'], 'arraydim': 1.0, 'np': study['np'], 'sw': study['spectralwidth'],
              'tr': study.pop('tr')}
    params['te'] = study['te']          # MATLAB typo `stuy=rmfield(study,'te')`: te stays in study
    params['gain'] = study.pop('gain')
    voxs = study.pop('voxs')
    params['vox1'] = str2double(voxs[0])
    params['vox2'] = str2double(voxs[1])
    params['vox3'] = str2double(voxs[2])
    study['params'] = params

    params['grpdly'] = read_grpdly(scan_dir)
    params['adcoverflow'] = read_adc_overflow(scan_dir)

    # 1) ser/fid
    nrep = int(study['nrep'])
    buffer = _read_ser_buffer(folder_exp, expnb)
    nbptsfid = buffer.size / (2 * study['nrep'])
    if nbptsfid != int(nbptsfid):
        raise ValueError('ser/fid length is not a multiple of 2*nrep')
    nbptsfid = int(nbptsfid)
    buffer_ser = buffer[:nrep * 2 * nbptsfid].reshape(nrep, 2 * nbptsfid)
    ser_re = buffer_ser[:, 0::2]
    ser_im = buffer_ser[:, 1::2]
    if study['ppm_ref'] != 0:
        offset_hz = study['ppm_ref'] * study['resfreq']
        dw = 1 / study['spectralwidth']
        t = colon(0, dw, (study['np'] / 2 - 1) * dw)
        arg = (2 * math.pi * offset_hz) * np.tile(t, (nrep, 1))
        shifted = (ser_re + 1j * ser_im) * np.exp(1j * arg)
        d_re, d_im = shifted.real, -shifted.imag
    else:
        d_re, d_im = ser_re, -ser_im
    d_re = d_re[:, None, :].copy()
    d_im = d_im[:, None, :] + 0.0

    if study['nrep'] > 1:
        filename = f'Bruker_{date[:10]}_{expnb}_{timeacq}_ser.mat'
        params['nt'] = study['nrep'] * study['nav']
    else:
        filename = f'Bruker_{date[:10]}_{expnb}_{timeacq}_fid.mat'
        params['nt'] = study['nav']

    voxvol = params['vox1'] * params['vox2'] * params['vox3']
    study['data'] = {'real': d_re * study['nav'] / params['gain'] / voxvol,
                     'imag': d_im * study['nav'] / params['gain'] / voxvol}
    study['filename'] = filename
    study['liststring'] = folder_exp + filename
    study['multiplicity'] = study['nrep']
    study['process'] = {
        'lsfid': round_half_away(params['grpdly']) + 1,
        'apodizefct': 'exponential',
        'apodparam1': np.zeros((1, nrep)),
        'apodparam2': np.zeros((1, nrep)),
        'transfsize': 0.0,
        'appltoarray1': 0.0,
        'appltoarray2': 0.0,
        'phasecorr0': np.zeros((1, nrep)),
        'phasecorr1': np.zeros((1, nrep)),
        'DCoffset': 0.0,
    }
    raw_dir = os.path.join(folder_results, 'raw')
    if save:
        os.makedirs(raw_dir, exist_ok=True)
        save_study(os.path.join(raw_dir, filename), study)
    study_ser = _copy(study)

    # 2) rawdata.job0: coil rephasing and combination
    scalingloops = np.ravel(study['scalingloops'])
    rxarrayphases = np.ravel(study['rxarrayphases'])
    nloops = scalingloops.size
    nav, nrep_f = study['nav'], study['nrep']
    raw = np.fromfile(scan_dir + '/rawdata.job0', dtype='<i4').astype(float)
    navrep = int(nav * nrep_f)
    nb = raw.size / (2 * nav * nrep_f * nloops)
    if nb != int(nb):
        raise ValueError('rawdata.job0 length is not a multiple of 2*NA*NR*ncoils')
    nb = int(nb)
    blocks = raw.reshape(navrep, nloops, nb, 2)
    comb_re = np.zeros((navrep, nb))
    comb_im = np.zeros((navrep, nb))
    for coil in range(nloops):
        re_c = blocks[:, coil, :, 0]
        im_c = blocks[:, coil, :, 1]
        ph = rxarrayphases[coil] / 180 * math.pi
        c, s = fdlibm.cos(ph), fdlibm.sin(ph)     # MATLAB scalar cos/sin = fdlibm (not glibc)
        comb_re = comb_re + (re_c * c - im_c * s) * scalingloops[coil]
        comb_im = comb_im + (re_c * s + im_c * c) * scalingloops[coil]
    norm = nloops * scalingloops[0]
    job_re = comb_re[:, None, :] / params['gain'] / voxvol * nav / norm
    job_im = (-comb_im)[:, None, :] / params['gain'] / voxvol * nav / norm
    study['datajob0'] = {'real': job_re, 'imag': job_im}
    del study['nav'], study['nrep']
    filename_job0 = f'Bruker_{date[:10]}_{expnb}_{timeacq}_rawdatajob0.mat'
    if save:
        save_study(os.path.join(raw_dir, filename_job0), study)
    # The refscan section of the MATLAB script only feeds a figure; nothing it computes is saved.
    return study_ser, study


def _copy(d):
    return {k: (_copy(v) if isinstance(v, dict) else v) for k, v in d.items()}


def save_study(path, study):
    savemat(path, {'study': study}, do_compression=True, oned_as='row')

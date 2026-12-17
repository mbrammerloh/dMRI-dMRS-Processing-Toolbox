"""Stage c: LCModel .RAW and .CONTROL files and the LCModel call.

Port of c_Quantif_LCModel_noabsquant_MB.m (compiled app of toolbox commit 6838f04). The files are written byte
for byte as MATLAB writes them, except for the TITLE line, which carries the current date and time."""

import glob
import os
import subprocess
from datetime import datetime

import numpy as np

from .fida import matlab_squeeze
from .matlab_compat import fmt_E, sprintf_i
from .preprocess import _load

_MONTHS = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec']


def _strip_exp(s):
    # MATLAB: strrep(s,'E+0','E+'); strrep(s,'E-0','E-')
    return s.replace('E+0', 'E+').replace('E-0', 'E-')


def matlab_datetime_now(now=None):
    """char(datetime) in MATLAB's default format, e.g. 16-Dec-2026 16:48:28 (locale independent)."""
    now = now or datetime.now()
    return f'{now.day:02d}-{_MONTHS[now.month - 1]}-{now.year:04d} {now:%H:%M:%S}'


def write_raw(path, real, imag, volume, tramp=1, ID=''):
    lines = [' \n $NMID\n', f" ID='{ID}'\n", " FMTDAT='(2E13.5)'\n",
             _strip_exp(f' TRAMP= {fmt_E(tramp)}\n'), _strip_exp(f' VOLUME= {fmt_E(volume)}\n'), ' $END\n']
    lines += [_strip_exp(f' {fmt_E(r)} {fmt_E(i)}\n') for r, i in zip(real, imag)]
    with open(path, 'w', newline='\n') as f:
        f.write(''.join(lines))


def write_control(path, filename_raw, basis_set, results_dir, raw_dir, title_time=None, shift_max=None):
    """shift_max=None: the compiled app's shift range (SHIFMN = -0.2,-0.1, SHIFMX = 0.3,0.3). A number (ppm)
    constrains both passes to +-shift_max: with the default range LCModel sometimes references a wrong singlet in
    high-b spectra (data shift 0.12-0.15 ppm, FWHM ~0.2 ppm); see COMBINATION_STRATEGIES.md."""
    shifmn, shifmx = ('-0.2,-0.1', '0.3,0.3') if shift_max is None else (f'{-shift_max},{-shift_max}',
                                                                           f'{shift_max},{shift_max}')
    use1 = ['NAA', 'Cr', 'PCr', 'Tau', 'Gln', 'Ins', 'PCho']
    s = [' $LCMODL\n', ' ATTH2O = 1.0\n', ' NCOMBI = 4\n',
         " CHCOMB(1) = 'NAA+NAAG'\n", " CHCOMB(2) = 'Glu+Gln'\n", " CHCOMB(3) = 'GPC+PCho'\n",
         " CHCOMB(4) = 'Cr+PCr'\n", 'NRATIO = 0\n', 'NSIMUL = 0\n', 'NOMIT = 0\n', f' NUSE1 = {len(use1)}\n']
    s += [f" CHUSE1({j}) = '{m}'\n" for j, m in enumerate(use1, 1)]
    s += [' CONREL = %.2f\n' % 8.0,
          f' DELTAT = {sprintf_i(2, 1.0 / 5000)}\n',      # MATLAB '%.2i' with a non-integer -> '%.2e'
          ' DKNTMN = %1.2f\n' % 0.25, ' DOECC = F\n', ' DOWS = F\n', ' DOREFS = T\n', ' FWHMBA = 0.0033\n',
          ' HZPPPM = %.3f\n' % 400.264, ' LCOORD = 9\n', " NAMREL = 'Cr+PCr'\n", ' NCALIB = 0\n',
          ' NUNFIL = %i\n' % 2048, " PGNORM = 'US'\n", ' PPMEND = %1.2f\n' % 0.2, ' PPMST = %1.2f\n' % 4.3,
          ' RFWHM = 1.8\n', ' VITRO = F\n', ' WCONC = %1.2f\n' % 44444, ' NEACH = 999\n',
          f' SHIFMN = {shifmn}\n', f' SHIFMX = {shifmx}\n', ' KEY = %i\n' % 210387309,
          " OWNER = 'Center for Biomedical Imaging, Lausanne'\n", f" FILBAS = '{basis_set}'\n",
          ' DEGPPM = 0\n', ' DEGZER = 0\n', ' SDDEGP = 10\n', ' SDDEGZ = 10\n',
          f" TITLE = '{filename_raw} {title_time or matlab_datetime_now()}'\n",
          f" FILPS = '{os.path.join(results_dir, filename_raw + '.ps')}'\n",
          f" FILCOO = '{os.path.join(results_dir, filename_raw + '.coord')}'\n",
          f" FILTAB = '{os.path.join(results_dir, filename_raw + '.table')}'\n",
          f" FILRAW = '{os.path.join(raw_dir, filename_raw + '.RAW')}'\n",
          ' $END']
    with open(path, 'w', newline='\n') as f:
        f.write(''.join(s))


def quantify(folder_results, scan_id, basis_set, lcm_path, run_lcmodel=True, shift_max=None):
    """Stage c for one scan: write .RAW (raw/) and .CONTROL (quantified/), then run LCModel."""
    folder_results = str(folder_results)
    foldersum = os.path.join(folder_results, 'processed', 'sum')
    raw_dir = os.path.join(folder_results, 'raw')
    results_dir = os.path.join(folder_results, 'quantified')
    os.makedirs(raw_dir, exist_ok=True)
    os.makedirs(results_dir, exist_ok=True)
    files = sorted(os.path.basename(p) for p in glob.glob(os.path.join(foldersum, '*.mat')))
    files = [f for f in files if f'_{scan_id}_' in f]
    if len(files) != 1:
        # MATLAB: `file.name` on a 0x1 or nx1 struct array errors / expands to several arguments
        raise RuntimeError(f'expected exactly one summed file for scan {scan_id} in {foldersum}, found {files}')
    name = files[0]
    study = _load(os.path.join(foldersum, name))
    filename_raw = name[:-4]
    nt = float(np.ravel(study['params']['nt'])[0])
    real = matlab_squeeze(np.asarray(study['data']['real'])).ravel() / nt
    imag = matlab_squeeze(np.asarray(study['data']['imag'])).ravel() / nt
    p = study['params']
    volume = float(np.ravel(p['vox1'])[0]) * float(np.ravel(p['vox2'])[0]) * float(np.ravel(p['vox3'])[0])
    write_raw(os.path.join(raw_dir, filename_raw + '.RAW'), real, imag, volume)
    control = os.path.join(results_dir, filename_raw + '.CONTROL')
    write_control(control, filename_raw, str(basis_set), results_dir, raw_dir, shift_max=shift_max)
    if run_lcmodel:
        subprocess.run(f'./lcmodel < "{control}"', shell=True, cwd=str(lcm_path),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    return control

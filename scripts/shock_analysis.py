
"""
Wind Interplanetary Shock Analysis

Reusable functions for magnetic fluctuation
analysis using Wind MFI and SWE measurements.

Independent computational research project.
"""

import math
import numpy as np
import pandas as pd
import cdflib

from pathlib import Path
from cdflib import CDF, cdfepoch
from scipy import signal, stats
from scipy.signal import welch
from scipy.stats import linregress
from scipy.integrate import trapezoid

MIN_WELCH_BLOCKS = 3
MIN_MAG_COVERAGE = 0.95
MIN_PLASMA_SAMPLES = 4
NPERSEG = 2048
CADENCE_TOLERANCE = 0.10

def read_clean(cdf, name):
    values = np.array(cdf.varget(name), dtype=float)
    attrs = cdf.varattsget(name)
    bad = ~np.isfinite(values)
    if 'FILLVAL' in attrs:
        bad |= values == attrs['FILLVAL']
    if 'VALIDMIN' in attrs:
        bad |= values < attrs['VALIDMIN']
    if 'VALIDMAX' in attrs:
        bad |= values > attrs['VALIDMAX']
    values[bad] = np.nan
    return values

def unit_vector(vector):
    magnitude = np.linalg.norm(vector)
    if not np.isfinite(magnitude) or magnitude < 1e-10:
        raise ValueError('Cannot determine a stable normal')
    return vector / magnitude

def load_shock_data(mfi_file, swe_file, method='nonlin'):
    if method not in ['nonlin', 'moment']:
        raise ValueError('Unknown plasma method')
    mfi_cdf = cdflib.CDF(mfi_file)
    swe_cdf = cdflib.CDF(swe_file)
    tB = pd.to_datetime(cdflib.cdfepoch.to_datetime(mfi_cdf.varget('Epoch')))
    magnetic = pd.DataFrame(read_clean(mfi_cdf, 'BGSE'), index=tB, columns=['Bx', 'By', 'Bz']).sort_index()
    magnetic['Bmag'] = np.linalg.norm(magnetic[['Bx', 'By', 'Bz']], axis=1)
    tP = pd.to_datetime(cdflib.cdfepoch.to_datetime(swe_cdf.varget('Epoch')))
    proton = pd.DataFrame({'density': read_clean(swe_cdf, f'Proton_Np_{method}').reshape(-1), 'Vx': read_clean(swe_cdf, f'Proton_VX_{method}').reshape(-1), 'Vy': read_clean(swe_cdf, f'Proton_VY_{method}').reshape(-1), 'Vz': read_clean(swe_cdf, f'Proton_VZ_{method}').reshape(-1), 'flag': swe_cdf.varget('fit_flag').reshape(-1)}, index=tP).sort_index()
    cols = ['density', 'Vx', 'Vy', 'Vz']
    if method == 'nonlin':
        proton.loc[proton['flag'] != 10, cols] = np.nan
    proton.loc[proton['density'] <= 0, 'density'] = np.nan
    proton['Vmag'] = np.linalg.norm(proton[['Vx', 'Vy', 'Vz']], axis=1)
    return (magnetic, proton)

def screen_magnetic_blocks(data, window=10, nperseg=NPERSEG):
    B = data[['Bx', 'By', 'Bz']].to_numpy(dtype=float)
    N = len(B)
    if N < 2:
        raise ValueError('Insufficient magnetic measurements')
    invalid = np.sum(~np.isfinite(B).all(axis=1))
    dt = np.diff(data.index.to_numpy()) / np.timedelta64(1, 's')
    if not np.isfinite(dt).all() or np.any(dt <= 0):
        raise ValueError('Invalid magnetic timestamps')
    cadence = np.median(dt)
    expected_samples = window * 60 / cadence
    coverage = N / expected_samples
    gap_indices = np.where(abs(dt - cadence) > CADENCE_TOLERANCE * cadence)[0] + 1
    boundaries = np.concatenate(([0], gap_indices, [N]))
    lengths = np.diff(boundaries)
    step = nperseg // 2
    total_blocks = 0
    used_samples = 0
    for length in lengths:
        if length >= nperseg:
            blocks = 1 + (length - nperseg) // step
            total_blocks += blocks
            used_samples += nperseg + (blocks - 1) * step
    reasons = []
    if invalid > 0:
        reasons.append('Invalid magnetic vectors')
    if not 0.08 <= cadence <= 0.11:
        reasons.append('Unexpected magnetic cadence')
    if coverage < MIN_MAG_COVERAGE:
        reasons.append('Insufficient magnetic coverage')
    if total_blocks < MIN_WELCH_BLOCKS:
        reasons.append('Insufficient complete Welch blocks')
    return {'Mag_samples': N, 'Cadence_s': cadence, 'Mag_coverage': coverage, 'Invalid_mag': invalid, 'Number_of_gaps': len(gap_indices), 'Longest_segment': max(lengths), 'Welch_blocks': total_blocks, 'Used_sample_percent': 100 * used_samples / N, 'Magnetic_pass': len(reasons) == 0, 'Magnetic_rejection': '; '.join(reasons)}

def gap_aware_psd(data, nperseg=2048, cadence_tolerance=0.1):
    B = data[['Bx', 'By', 'Bz']].to_numpy(dtype=float)
    times = pd.DatetimeIndex(data.index)
    if len(B) < nperseg:
        raise ValueError('Insufficient magnetic samples')
    if not np.isfinite(B).all():
        raise ValueError('Invalid magnetic field values')
    dt = np.diff(times.to_numpy()) / np.timedelta64(1, 's')
    if not np.isfinite(dt).all() or np.any(dt <= 0):
        raise ValueError('Invalid or non-increasing timestamps')
    cadence = np.median(dt)
    fs = 1.0 / cadence
    gap_indices = np.where(np.abs(dt - cadence) > cadence_tolerance * cadence)[0] + 1
    segments = np.split(B, gap_indices)
    noverlap = nperseg // 2
    step = nperseg - noverlap
    weighted_psd = None
    total_blocks = 0
    usable_segments = 0
    segment_lengths = []
    used_samples = 0
    for segment in segments:
        length = len(segment)
        segment_lengths.append(length)
        if length < nperseg:
            continue
        number_of_blocks = 1 + (length - nperseg) // step
        frequency, component_psd = welch(segment, fs=fs, window='hann', nperseg=nperseg, noverlap=noverlap, detrend='linear', scaling='density', average='mean', axis=0)
        trace_psd = component_psd.sum(axis=1)
        if weighted_psd is None:
            weighted_psd = trace_psd * number_of_blocks
        else:
            weighted_psd += trace_psd * number_of_blocks
        total_blocks += number_of_blocks
        usable_segments += 1
        used_samples += nperseg + (number_of_blocks - 1) * step
    if total_blocks == 0:
        raise ValueError('No uninterrupted Welch blocks available')
    psd = weighted_psd / total_blocks
    diagnostics = {'Total_samples': len(B), 'Cadence_s': cadence, 'Sampling_frequency_Hz': fs, 'Number_of_gaps': len(gap_indices), 'Total_segments': len(segments), 'Usable_segments': usable_segments, 'Longest_segment': max(segment_lengths), 'Welch_blocks': total_blocks, 'Used_samples': used_samples, 'Used_sample_fraction': used_samples / len(B), 'Frequency_resolution_Hz': fs / nperseg}
    return (frequency, psd, diagnostics)

def fit_spectral_slope(f, psd, fmin, fmax):
    mask = (f >= fmin) & (f <= fmax) & (psd > 0) & np.isfinite(psd)
    if np.sum(mask) < 5:
        raise ValueError('Too few frequency bins')
    fit = linregress(np.log10(f[mask]), np.log10(psd[mask]))
    return (fit, mask)

def relative_fluctuation(B):
    B_mean = np.mean(B, axis=0)
    dB = B - B_mean
    rms = np.sqrt(np.mean(np.sum(dB ** 2, axis=1)))
    B0 = np.linalg.norm(B_mean)
    return rms / B0

def theta_Bn(B, normal):

    bx, by, bz = map(float, B)
    nx, ny, nz = map(float, normal)

    B_norm = math.hypot(bx, by, bz)
    n_norm = math.hypot(nx, ny, nz)

    if (
        not math.isfinite(B_norm)
        or not math.isfinite(n_norm)
        or B_norm < 1e-10
        or n_norm < 1e-10
    ):
        return math.nan

    dot = bx*nx + by*ny + bz*nz

    cx = by*nz - bz*ny
    cy = bz*nx - bx*nz
    cz = bx*ny - by*nx

    cross_norm = math.hypot(cx, cy, cz)

    return math.degrees(
        math.atan2(
            cross_norm,
            math.fabs(dot)
        )
    )


def analyze_shock_revised(magnetic, plasma, crossing_time, window=10, buffer=1, fmin=0.02, fmax=0.2, min_blocks=3):
    t0 = pd.Timestamp(crossing_time)
    up_start = t0 - pd.Timedelta(minutes=window + buffer)
    up_end = t0 - pd.Timedelta(minutes=buffer)
    down_start = t0 + pd.Timedelta(minutes=buffer)
    down_end = t0 + pd.Timedelta(minutes=window + buffer)
    B_cols = ['Bx', 'By', 'Bz']
    V_cols = ['Vx', 'Vy', 'Vz']
    P_cols = ['density'] + V_cols
    up_mag = magnetic.loc[up_start:up_end].copy()
    down_mag = magnetic.loc[down_start:down_end].copy()
    up_plasma = plasma.loc[up_start:up_end, P_cols].dropna()
    down_plasma = plasma.loc[down_start:down_end, P_cols].dropna()
    min_plasma = max(2, int(np.ceil(4 * window / 10)))
    if min(len(up_plasma), len(down_plasma)) < min_plasma:
        raise ValueError('Insufficient plasma measurements')
    for region in [up_mag, down_mag]:
        quality = screen_magnetic_blocks(region, window=window)
        if quality['Invalid_mag'] > 0:
            raise ValueError('Invalid magnetic measurements')
        if quality['Mag_coverage'] < 0.95:
            raise ValueError('Insufficient magnetic coverage')
        if not 0.08 <= quality['Cadence_s'] <= 0.11:
            raise ValueError('Unexpected sampling cadence')
    B_up = up_mag[B_cols].to_numpy()
    B_down = down_mag[B_cols].to_numpy()
    B1 = B_up.mean(axis=0)
    B2 = B_down.mean(axis=0)
    V1 = up_plasma[V_cols].mean().to_numpy()
    V2 = down_plasma[V_cols].mean().to_numpy()
    n1 = up_plasma['density'].mean()
    n2 = down_plasma['density'].mean()
    density_compression = n2 / n1
    Bmag1 = np.linalg.norm(B_up, axis=1).mean()
    Bmag2 = np.linalg.norm(B_down, axis=1).mean()
    magnetic_compression = Bmag2 / Bmag1
    dB = B2 - B1
    dV = V2 - V1
    normal_MC = np.cross(np.cross(B1, B2), dB)
    normal_VC = dV
    normal_MX3 = np.cross(np.cross(dB, dV), dB)
    theta_MC = theta_Bn(B1, normal_MC)
    theta_VC = theta_Bn(B1, normal_VC)
    theta_MX3 = theta_Bn(B1, normal_MX3)
    f_up, psd_up, diag_up = gap_aware_psd(up_mag, nperseg=2048)
    f_down, psd_down, diag_down = gap_aware_psd(down_mag, nperseg=2048)
    if min(diag_up['Welch_blocks'], diag_down['Welch_blocks']) < min_blocks:
        raise ValueError('Insufficient complete Welch blocks')
    if not np.allclose(f_up, f_down, rtol=1e-08, atol=1e-12):
        raise ValueError('Upstream/downstream frequency grids differ')
    frequency = f_up
    fit_up, _ = fit_spectral_slope(frequency, psd_up, fmin, fmax)
    fit_down, _ = fit_spectral_slope(frequency, psd_down, fmin, fmax)
    slope_change = fit_down.slope - fit_up.slope
    mask = (frequency >= fmin) & (frequency <= fmax)
    power_up = trapezoid(psd_up[mask], frequency[mask])
    power_down = trapezoid(psd_down[mask], frequency[mask])
    if power_up <= 0 or power_down <= 0:
        raise ValueError('Non-positive integrated spectral power')
    band_power_ratio = power_down / power_up
    index_ref = np.argmin(abs(frequency - 0.05))
    psd_ratio = psd_down[index_ref] / psd_up[index_ref]
    fluct_up = relative_fluctuation(B_up)
    fluct_down = relative_fluctuation(B_down)
    result = {'Shock_time_UTC': t0, 'Window_min': window, 'Buffer_min': buffer, 'Density_up': n1, 'Density_down': n2, 'Density_compression': density_compression, 'Magnetic_compression': magnetic_compression, 'Mean_B_up_nT': Bmag1, 'Mean_B_down_nT': Bmag2, 'Speed_up_kms': np.linalg.norm(V1), 'Speed_down_kms': np.linalg.norm(V2), 'Theta_MC': theta_MC, 'Theta_VC': theta_VC, 'Theta_MX3': theta_MX3, 'Slope_up': fit_up.slope, 'Slope_down': fit_down.slope, 'Slope_change': slope_change, 'R2_up': fit_up.rvalue ** 2, 'R2_down': fit_down.rvalue ** 2, 'Band_power_up': power_up, 'Band_power_down': power_down, 'Band_power_ratio': band_power_ratio, 'PSD_ratio_005Hz': psd_ratio, 'Reference_frequency_Hz': frequency[index_ref], 'Relative_fluctuation_up': fluct_up, 'Relative_fluctuation_down': fluct_down, 'Relative_fluctuation_ratio': fluct_down / fluct_up, 'Welch_blocks_up': diag_up['Welch_blocks'], 'Welch_blocks_down': diag_down['Welch_blocks'], 'Magnetic_gaps_up': diag_up['Number_of_gaps'], 'Magnetic_gaps_down': diag_down['Number_of_gaps'], 'Used_samples_percent_up': 100 * diag_up['Used_sample_fraction'], 'Used_samples_percent_down': 100 * diag_down['Used_sample_fraction'], 'Plasma_samples_up': len(up_plasma), 'Plasma_samples_down': len(down_plasma), 'Fit_min_Hz': fmin, 'Fit_max_Hz': fmax}
    spectra = pd.DataFrame({'Frequency_Hz': frequency, 'PSD_upstream': psd_up, 'PSD_downstream': psd_down})
    return (result, spectra)

def load_selected_event(event):
    mfi_files = event['Revised_MFI_files'].split('; ')
    swe_files = event['Revised_SWE_files'].split('; ')
    magnetic_parts = []
    plasma_parts = []
    for mfi_file, swe_file in zip(mfi_files, swe_files):
        magnetic, plasma = load_shock_data(mfi_file, swe_file, method='moment')
        magnetic_parts.append(magnetic)
        plasma_parts.append(plasma)
    magnetic = pd.concat(magnetic_parts).sort_index()
    plasma = pd.concat(plasma_parts).sort_index()
    magnetic = magnetic[~magnetic.index.duplicated(keep='first')]
    plasma = plasma[~plasma.index.duplicated(keep='first')]
    return (magnetic, plasma)

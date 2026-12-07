# -*- coding: utf-8 -*-
"""
Created on Mon Dec  7 16:43:28 2026

@author: KollarLab
"""

import numpy as np
from scipy.optimize import curve_fit, differential_evolution
import matplotlib.pyplot as plt
import lmfit

def T2DR_model(x, tau1, tau2, amp, offset, freq, phi):
    return (
        amp
        * (
            1
            - np.exp(-x / tau1)
            * (1 - np.cos(2 * np.pi * freq * x + phi) * np.exp(-x / tau2))
            / 2
        )
        + offset
    )


def fit_T2DR(taus, amps, fit_guess=None, bounds=None):
    taus = np.asarray(taus, dtype=np.float64)
    amps = np.asarray(amps, dtype=np.float64)
    ts = np.linspace(np.min(taus), np.max(taus), 10 * len(taus))

    # 6 physical bounds: [tau1, tau2, amp, offset, freq, phi]
    if bounds is None:
        t_max = np.max(taus)
        dt = np.min(np.diff(np.sort(taus))) if len(taus) > 1 else t_max / 10
        nyquist_freq = 0.5 / dt  # Prevents aliasing to absurdly high frequencies
        y_span = np.ptp(amps)

        lower = [1e-9, 1e-9, -2 * y_span, np.min(amps) - y_span, 0.0, -np.pi]
        upper = [
            10 * t_max,
            10 * t_max,
            2 * y_span,
            np.max(amps) + y_span,
            nyquist_freq,
            np.pi,
        ]
        bounds = (lower, upper)

    # Step 1: Global search if no reliable guess is provided
    if fit_guess is None:
        de_bounds = list(zip(bounds[0], bounds[1]))

        def loss(params):
            return np.sum((T2DR_model(taus, *params) - amps) ** 2)

        res = differential_evolution(loss, de_bounds, seed=42, tol=1e-5)
        fit_guess = res.x

    # Step 2: Local polish with curve_fit
    try:
        fit_out, pcov = curve_fit(
            T2DR_model,
            taus,
            amps,
            p0=fit_guess,
            bounds=bounds,
            maxfev=10000,
        )
        tau1, tau2, amp, offset, freq, phi = fit_out
        fit_curve = T2DR_model(ts, *fit_out)
        return tau1, tau2, amp, offset, freq, phi, ts, fit_curve

    except RuntimeError as e:
        print(f"Fit did not converge: {e}")
        return 0, 0, 0, 0, 0, 0, ts, np.zeros_like(ts)
    
def T2_model(x, tau, amp, offset, freq, phi):
    return amp * np.cos(2 * np.pi * freq * x + phi) * np.exp(-x / tau) + offset


def _estimate_T2_guess(taus, amps):
    """Automatically estimates [tau, amp, offset, freq, phi] from Ramsey data."""
    offset_guess = np.mean(amps)
    y_centered = amps - offset_guess
    amp_guess = 0.5 * np.ptp(amps)
    tau_guess = 0.5 * (np.max(taus) - np.min(taus))

    # Check if taus are uniformly spaced for fast FFT estimation
    diffs = np.diff(taus)
    is_uniform = np.allclose(diffs, diffs[0], rtol=1e-3)

    if is_uniform and len(taus) >= 4:
        dt = diffs[0]
        # Zero-pad FFT for finer frequency resolution
        n_fft = max(256, 8 * len(taus))
        fft_vals = np.fft.rfft(y_centered, n=n_fft)
        fft_freqs = np.fft.rfftfreq(n_fft, d=dt)

        # Ignore DC bin (index 0) to avoid picking up residual offset
        peak_idx = np.argmax(np.abs(fft_vals[1:])) + 1
        freq_guess = fft_freqs[peak_idx]
        phi_guess = np.angle(fft_vals[peak_idx])
    else:
        # Fallback for unevenly spaced taus: coarse frequency scan
        dt_min = np.min(diffs)
        test_freqs = np.linspace(0, 0.5 / dt_min, 200)
        best_power = -1.0
        freq_guess, phi_guess = 0.0, 0.0
        for f in test_freqs:
            z = np.sum(y_centered * np.exp(-1j * 2 * np.pi * f * taus))
            if np.abs(z) > best_power:
                best_power = np.abs(z)
                freq_guess = f
                phi_guess = np.angle(z)

    return [tau_guess, amp_guess, offset_guess, freq_guess, phi_guess]


def fit_T2(taus, amps, fit_guess=None):
    taus = np.asarray(taus, dtype=np.float64)
    amps = np.asarray(amps, dtype=np.float64)
    ts = np.linspace(np.min(taus), np.max(taus), 10 * len(taus))

    if fit_guess is None:
        fit_guess = _estimate_T2_guess(taus, amps)

    # Set physical bounds based on data scale
    t_span = np.max(taus) - np.min(taus)
    dt_min = np.min(np.diff(np.sort(taus))) if len(taus) > 1 else t_span / 10
    nyquist = 0.5 / dt_min
    y_span = np.ptp(amps)

    # Keep amp >= 0 and freq >= 0 so phase (phi) is unambiguous
    lower = [1e-9, 0.0, np.min(amps) - y_span, 0.0, -2 * np.pi]
    upper = [20 * t_span, 2 * y_span, np.max(amps) + y_span, nyquist, 2 * np.pi]

    # Clip initial guess safely inside bounds
    p0 = np.clip(
        fit_guess, np.array(lower) + 1e-12, np.array(upper) - 1e-12
    )

    try:
        fit_out, pcov = curve_fit(
            T2_model,
            taus,
            amps,
            p0=p0,
            bounds=(lower, upper),
            maxfev=10000,
        )
        tau, amp, offset, freq, phi = fit_out
        # Wrap final phase cleanly into [-pi, pi]
        phi = (phi + np.pi) % (2 * np.pi) - np.pi
        fit_curve = T2_model(ts, tau, amp, offset, freq, phi)
        return tau, amp, offset, freq, phi, ts, fit_curve

    except RuntimeError as e:
        print(f"Fit did not converge: {e}")
        return 0, 0, 0, 0, 0, ts, np.zeros_like(ts)
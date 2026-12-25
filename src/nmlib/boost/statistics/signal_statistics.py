"""signal_statistics

(C) Copyright Nick Thompson 2018.

Translated from boost/math/statistics/signal_statistics.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def hoyer_sparsity(first, last):
    l1 = 0.0
    l2 = 0.0
    n = 0
    it = first
    while it[1] != last[1]:
        tmp = abs(it[0][it[1]])
        l1 += tmp
        l2 += tmp * tmp
        n = n + 1
        it = (it[0], it[1] + 1)
    rootn = _sqrt(float(n))
    return _div(rootn - _div(l1, _sqrt(l2)), rootn - 1.0)
def hoyer_sparsity_2(v):
    return hoyer_sparsity((v, 0), (v, len(v)))
def oracle_snr(signal, noisy_signal):
    numerator = 0.0
    denominator = 0.0
    for i in range(len(signal)):
        numerator += signal[i] * signal[i]
        denominator += (signal[i] - noisy_signal[i]) * (signal[i] - noisy_signal[i])
    if numerator == 0.0 and denominator == 0.0:
        return _nan
    if denominator == 0.0:
        return _inf
    return _div(numerator, denominator)
def mean_invariant_oracle_snr(signal, noisy_signal):
    mu = mean_4(signal)
    numerator = 0.0
    denominator = 0.0
    for i in range(len(signal)):
        tmp = signal[i] - mu
        numerator += tmp * tmp
        denominator += (signal[i] - noisy_signal[i]) * (signal[i] - noisy_signal[i])
    if numerator == 0.0 and denominator == 0.0:
        return _nan
    if denominator == 0.0:
        return _inf
    return _div(numerator, denominator)
def mean_invariant_oracle_snr_db(signal, noisy_signal):
    return 10.0 * _log10(mean_invariant_oracle_snr(signal, noisy_signal))
def oracle_snr_db(signal, noisy_signal):
    return 10.0 * _log10(oracle_snr(signal, noisy_signal))
def m2m4_snr_estimator(first, last, estimated_signal_kurtosis, estimated_noise_kurtosis):
    _tup = first_four_moments_2(first, last)
    M1 = _tup[0]
    M2 = _tup[1]
    M3 = _tup[2]
    M4 = _tup[3]
    if M4 == 0.0:
        return _inf
    kw = estimated_noise_kurtosis
    ka = estimated_signal_kurtosis
    a = ka + kw - 6.0
    bs = 2.0 * M2 * (3.0 - kw)
    cs = kw * M2 * M2 - M4
    bn = 2.0 * M2 * (3.0 - ka)
    cn = ka * M2 * M2 - M4
    _tup2 = quadratic_roots(a, bs, cs)
    S0 = _tup2[0]
    S1 = _tup2[1]
    if S1 > 0.0:
        N = M2 - S1
        if N > 0.0:
            return _div(S1, N)
        if S0 > 0.0:
            N = M2 - S0
            if N > 0.0:
                return _div(S0, N)
    _tup3 = quadratic_roots(a, bn, cn)
    N0 = _tup3[0]
    N1 = _tup3[1]
    if N1 > 0.0:
        S = M2 - N1
        if S > 0.0:
            return _div(S, N1)
        if N0 > 0.0:
            S = M2 - N0
            if S > 0.0:
                return _div(S, N0)
    return _nan
def m2m4_snr_estimator_2(noisy_signal, estimated_signal_kurtosis, estimated_noise_kurtosis):
    return m2m4_snr_estimator((noisy_signal, 0), (noisy_signal, len(noisy_signal)), estimated_signal_kurtosis, estimated_noise_kurtosis)
def m2m4_snr_estimator_db(noisy_signal, estimated_signal_kurtosis, estimated_noise_kurtosis):
    return 10.0 * _log10(m2m4_snr_estimator_2(noisy_signal, estimated_signal_kurtosis, estimated_noise_kurtosis))

# names of other modules; imported last because the modules refer to each other
from ..statistics.univariate_statistics import first_four_moments_2, mean_4
from ..tools.roots import quadratic_roots

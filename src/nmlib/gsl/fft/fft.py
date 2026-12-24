"""Translated from fft/fft.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _cos, _cpy, _fdiv, _i32, _sin, _sqrt
from .._types import gsl_fft_complex_wavetable, gsl_fft_complex_workspace, gsl_fft_halfcomplex_wavetable, gsl_fft_real_wavetable, gsl_fft_real_workspace
_fft_complex_factorize_complex_subtransforms = [7, 6, 5, 4, 3, 2, 0]
_fft_halfcomplex_factorize_halfcomplex_subtransforms = [5, 4, 3, 2, 0]
_fft_real_factorize_real_subtransforms = [5, 4, 3, 2, 0]

def fft_complex_bitreverse_order(data, stride, n, logn):
    data_b, data_o = data or _N
    j = 0
    logn = 0
    for i in range(n - 1 & 18446744073709551615):
        k = n // 2
        if i < j:
            tmp_real = data_b[data_o + 2 * stride * i]
            tmp_imag = data_b[data_o + (2 * stride * i + 1)]
            data_b[data_o + 2 * stride * i] = data_b[data_o + 2 * stride * j]
            data_b[data_o + (2 * stride * i + 1)] = data_b[data_o + (2 * stride * j + 1)]
            data_b[data_o + 2 * stride * j] = tmp_real
            data_b[data_o + (2 * stride * j + 1)] = tmp_imag
        while k <= j:
            j = j - k & 18446744073709551615
            k = k // 2
        j += k
    return 0

def fft_real_bitreverse_order(data, stride, n, logn):
    data_b, data_o = data or _N
    j = 0
    logn = 0
    for i in range(n - 1 & 18446744073709551615):
        k = n // 2
        if i < j:
            tmp = data_b[data_o + stride * i]
            data_b[data_o + stride * i] = data_b[data_o + stride * j]
            data_b[data_o + stride * j] = tmp
        while k <= j:
            j = j - k & 18446744073709551615
            k = k // 2
        j += k
    return 0

def fft_complex_factorize(n, nf, factors):
    status = fft_factorize(n, (_fft_complex_factorize_complex_subtransforms, 0), nf, factors)
    return status

def fft_halfcomplex_factorize(n, nf, factors):
    status = fft_factorize(n, (_fft_halfcomplex_factorize_halfcomplex_subtransforms, 0), nf, factors)
    return status

def fft_real_factorize(n, nf, factors):
    status = fft_factorize(n, (_fft_real_factorize_real_subtransforms, 0), nf, factors)
    return status

def fft_factorize(n, implemented_subtransforms, n_factors, factors):
    implemented_subtransforms_b, implemented_subtransforms_o = implemented_subtransforms or _N
    factors_b, factors_o = factors or _N
    nf = 0
    ntest = n
    i = 0
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return 1
    if n == 1:
        factors_b[factors_o] = 1
        n_factors[0][n_factors[1]] = 1
        return 0
    while implemented_subtransforms_b[implemented_subtransforms_o + i] and ntest != 1:
        factor = implemented_subtransforms_b[implemented_subtransforms_o + i]
        while ntest % factor == 0:
            ntest = ntest // factor
            factors_b[factors_o + nf] = factor
            nf += 1
        i += 1
    factor = 2
    while ntest % factor == 0 and ntest != 1:
        ntest = ntest // factor
        factors_b[factors_o + nf] = factor
        nf += 1
    factor = 3
    while ntest != 1:
        while ntest % factor != 0:
            factor = factor + 2
        ntest = ntest // factor
        factors_b[factors_o + nf] = factor
        nf += 1
    product = 1
    for i in range(nf):
        product *= factors_b[factors_o + i]
    else:
        i = max(0, nf)
    if product != n:
        gsl_error('factorization failed', 7)
        return 7
    n_factors[0][n_factors[1]] = nf
    return 0

def fft_binary_logn(n):
    binary_logn = 0
    k = 1
    while k < n:
        k = k * 2
        binary_logn += 1
    ntest = 1 << binary_logn & 18446744073709551615
    if n != ntest:
        return -1
    return binary_logn

def gsl_fft_complex_wavetable_alloc(n):
    n_factors = [0]
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return None
    wavetable = gsl_fft_complex_wavetable()
    if wavetable is None:
        gsl_error('failed to allocate struct', 8)
        return None
    wavetable.trig = ([0.0] * (2 * n), 0)
    if wavetable.trig is None:
        gsl_error('failed to allocate trigonometric lookup table', 8)
        return None
    wavetable.n = n
    status = fft_complex_factorize(n, (n_factors, 0), (wavetable.factor, 0))
    if status:
        gsl_error('factorization failed', 6)
        return None
    wavetable.nf = n_factors[0]
    d_theta = _fdiv(-6.283185307179586, float(n))
    t = 0
    product = 1
    i = 0
    while i < n_factors[0]:
        factor = wavetable.factor[i]
        wavetable.twiddle[i] = (wavetable.trig[0], wavetable.trig[1] + 2 * t)
        product_1 = product
        product *= factor
        q = n // product
        for j in range(1, factor):
            m = 0
            for k in range(1, q + 1):
                m = m + j * product_1
                m = m % n
                theta = d_theta * m
                wavetable.trig[0][wavetable.trig[1] + 2 * t] = _cos(theta)
                wavetable.trig[0][wavetable.trig[1] + 2 * t + 1] = _sin(theta)
                t += 1
        i += 1
    if t > n:
        gsl_error('overflowed trigonometric lookup table', 7)
        return None
    return wavetable

def gsl_fft_complex_workspace_alloc(n):
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return None
    workspace = gsl_fft_complex_workspace()
    if workspace is None:
        gsl_error('failed to allocate struct', 8)
        return None
    workspace.n = n
    workspace.scratch = ([0.0] * (2 * n), 0)
    if workspace.scratch is None:
        gsl_error('failed to allocate scratch space', 8)
        return None
    return workspace

def gsl_fft_complex_wavetable_free(wavetable):
    if not wavetable is not None:
        return
    wavetable.trig = ([0.0, 0.0], 0)

def gsl_fft_complex_workspace_free(workspace):
    if not workspace is not None:
        return
    workspace.scratch = None

def gsl_fft_complex_memcpy(dest, src):
    if dest.n != src.n:
        gsl_error('length of src and dest do not match', 4)
        return 4
    n = dest.n
    nf = dest.nf
    _cpy(dest.trig, src.trig, 2 * ((n * 8 & 18446744073709551615) // 16))
    for i in range(nf):
        dest.twiddle[i] = (dest.trig[0], dest.trig[1] + 2 * ((src.twiddle[i][1] - src.trig[1]) // 2))
    return 0

def gsl_fft_complex_forward(data, stride, n, wavetable, work):
    sign = -1
    status = gsl_fft_complex_transform(data, stride, n, wavetable, work, sign)
    return status

def gsl_fft_complex_backward(data, stride, n, wavetable, work):
    sign = 1
    status = gsl_fft_complex_transform(data, stride, n, wavetable, work, sign)
    return status

def gsl_fft_complex_inverse(data, stride, n, wavetable, work):
    data_b, data_o = data or _N
    sign = 1
    status = gsl_fft_complex_transform(data, stride, n, wavetable, work, sign)
    if status:
        return status
    norm = _fdiv(1.0, float(n))
    for i in range(n):
        data_b[data_o + 2 * stride * i] *= norm
        data_b[data_o + (2 * stride * i + 1)] *= norm
    return status

def gsl_fft_complex_transform(data, stride, n, wavetable, work, sign):
    data_b, data_o = data or _N
    nf = wavetable.nf
    product = 1
    state = 0
    scratch = work.scratch
    scratch_b, scratch_o = scratch or _N
    in_ = data
    istride = stride
    out = scratch
    ostride = 1
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return 1
    if n == 1:
        return 0
    if n != wavetable.n:
        gsl_error('wavetable does not match length of data', 4)
        return 4
    if n != work.n:
        gsl_error('workspace does not match length of data', 4)
        return 4
    for i in range(nf):
        factor = wavetable.factor[i]
        product *= factor
        q = n // product
        if state == 0:
            in_ = data
            istride = stride
            out = scratch
            ostride = 1
            state = 1
        else:
            in_ = scratch
            istride = 1
            out = data
            ostride = stride
            state = 0
        if factor == 2:
            twiddle1 = wavetable.twiddle[i]
            fft_complex_pass_2(in_, istride, out, ostride, sign, product, n, twiddle1)
        elif factor == 3:
            twiddle1 = wavetable.twiddle[i]
            twiddle2 = (twiddle1[0], twiddle1[1] + 2 * q)
            fft_complex_pass_3(in_, istride, out, ostride, sign, product, n, twiddle1, twiddle2)
        elif factor == 4:
            twiddle1 = wavetable.twiddle[i]
            twiddle2 = (twiddle1[0], twiddle1[1] + 2 * q)
            twiddle3 = (twiddle2[0], twiddle2[1] + 2 * q)
            fft_complex_pass_4(in_, istride, out, ostride, sign, product, n, twiddle1, twiddle2, twiddle3)
        elif factor == 5:
            twiddle1 = wavetable.twiddle[i]
            twiddle2 = (twiddle1[0], twiddle1[1] + 2 * q)
            twiddle3 = (twiddle2[0], twiddle2[1] + 2 * q)
            twiddle4 = (twiddle3[0], twiddle3[1] + 2 * q)
            fft_complex_pass_5(in_, istride, out, ostride, sign, product, n, twiddle1, twiddle2, twiddle3, twiddle4)
        elif factor == 6:
            twiddle1 = wavetable.twiddle[i]
            twiddle2 = (twiddle1[0], twiddle1[1] + 2 * q)
            twiddle3 = (twiddle2[0], twiddle2[1] + 2 * q)
            twiddle4 = (twiddle3[0], twiddle3[1] + 2 * q)
            twiddle5 = (twiddle4[0], twiddle4[1] + 2 * q)
            fft_complex_pass_6(in_, istride, out, ostride, sign, product, n, twiddle1, twiddle2, twiddle3, twiddle4, twiddle5)
        elif factor == 7:
            twiddle1 = wavetable.twiddle[i]
            twiddle2 = (twiddle1[0], twiddle1[1] + 2 * q)
            twiddle3 = (twiddle2[0], twiddle2[1] + 2 * q)
            twiddle4 = (twiddle3[0], twiddle3[1] + 2 * q)
            twiddle5 = (twiddle4[0], twiddle4[1] + 2 * q)
            twiddle6 = (twiddle5[0], twiddle5[1] + 2 * q)
            fft_complex_pass_7(in_, istride, out, ostride, sign, product, n, twiddle1, twiddle2, twiddle3, twiddle4, twiddle5, twiddle6)
        else:
            twiddle1 = wavetable.twiddle[i]
            fft_complex_pass_n(in_, istride, out, ostride, sign, factor, product, n, twiddle1)
    if state == 1:
        for i in range(n):
            data_b[data_o + 2 * stride * i] = scratch_b[scratch_o + 2 * i]
            data_b[data_o + (2 * stride * i + 1)] = scratch_b[scratch_o + (2 * i + 1)]
    return 0

def fft_complex_pass_2(in_, istride, out, ostride, sign, product, n, twiddle):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle_b, twiddle_o = twiddle or _N
    i = 0
    j = 0
    factor = 2
    m = n // factor
    q = n // product
    product_1 = product // factor
    jump = (factor - 1) * product_1 & 18446744073709551615
    for k in range(q):
        if k == 0:
            w_real = 1.0
            w_imag = 0.0
        elif sign == -1:
            w_real = twiddle_b[twiddle_o + 2 * (k - 1)]
            w_imag = twiddle_b[twiddle_o + 2 * (k - 1) + 1]
        else:
            w_real = twiddle_b[twiddle_o + 2 * (k - 1)]
            w_imag = -twiddle_b[twiddle_o + 2 * (k - 1) + 1]
        for k1 in range(product_1):
            z0_real = in__b[in__o + 2 * istride * i]
            z0_imag = in__b[in__o + (2 * istride * i + 1)]
            z1_real = in__b[in__o + 2 * istride * (i + m)]
            z1_imag = in__b[in__o + (2 * istride * (i + m) + 1)]
            x0_real = z0_real + z1_real
            x0_imag = z0_imag + z1_imag
            x1_real = z0_real - z1_real
            x1_imag = z0_imag - z1_imag
            out_b[out_o + 2 * ostride * j] = x0_real
            out_b[out_o + (2 * ostride * j + 1)] = x0_imag
            out_b[out_o + 2 * ostride * (j + product_1)] = w_real * x1_real - w_imag * x1_imag
            out_b[out_o + (2 * ostride * (j + product_1) + 1)] = w_real * x1_imag + w_imag * x1_real
            i += 1
            j += 1
        j += jump
    return 0

def fft_complex_pass_3(in_, istride, out, ostride, sign, product, n, twiddle1, twiddle2):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle1_b, twiddle1_o = twiddle1 or _N
    twiddle2_b, twiddle2_o = twiddle2 or _N
    i = 0
    j = 0
    factor = 3
    m = n // factor
    q = n // product
    product_1 = product // factor
    jump = (factor - 1) * product_1 & 18446744073709551615
    tau = _sqrt(3.0) / 2.0
    for k in range(q):
        if k == 0:
            w1_real = 1.0
            w1_imag = 0.0
            w2_real = 1.0
            w2_imag = 0.0
        elif sign == -1:
            w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
            w1_imag = twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
            w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
            w2_imag = twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
        else:
            w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
            w1_imag = -twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
            w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
            w2_imag = -twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
        for k1 in range(product_1):
            z0_real = in__b[in__o + 2 * istride * i]
            z0_imag = in__b[in__o + (2 * istride * i + 1)]
            z1_real = in__b[in__o + 2 * istride * (i + m)]
            z1_imag = in__b[in__o + (2 * istride * (i + m) + 1)]
            z2_real = in__b[in__o + 2 * istride * (i + 2 * m)]
            z2_imag = in__b[in__o + (2 * istride * (i + 2 * m) + 1)]
            t1_real = z1_real + z2_real
            t1_imag = z1_imag + z2_imag
            t2_real = z0_real - t1_real / 2.0
            t2_imag = z0_imag - t1_imag / 2.0
            t3_real = sign * tau * (z1_real - z2_real)
            t3_imag = sign * tau * (z1_imag - z2_imag)
            x0_real = z0_real + t1_real
            x0_imag = z0_imag + t1_imag
            x1_real = t2_real - t3_imag
            x1_imag = t2_imag + t3_real
            x2_real = t2_real + t3_imag
            x2_imag = t2_imag - t3_real
            out_b[out_o + 2 * ostride * j] = x0_real
            out_b[out_o + (2 * ostride * j + 1)] = x0_imag
            out_b[out_o + 2 * ostride * (j + product_1)] = w1_real * x1_real - w1_imag * x1_imag
            out_b[out_o + (2 * ostride * (j + product_1) + 1)] = w1_real * x1_imag + w1_imag * x1_real
            out_b[out_o + 2 * ostride * (j + 2 * product_1)] = w2_real * x2_real - w2_imag * x2_imag
            out_b[out_o + (2 * ostride * (j + 2 * product_1) + 1)] = w2_real * x2_imag + w2_imag * x2_real
            i += 1
            j += 1
        j += jump
    return 0

def fft_complex_pass_4(in_, istride, out, ostride, sign, product, n, twiddle1, twiddle2, twiddle3):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle1_b, twiddle1_o = twiddle1 or _N
    twiddle2_b, twiddle2_o = twiddle2 or _N
    twiddle3_b, twiddle3_o = twiddle3 or _N
    i = 0
    j = 0
    factor = 4
    m = n // factor
    q = n // product
    p_1 = product // factor
    jump = (factor - 1) * p_1 & 18446744073709551615
    for k in range(q):
        if k == 0:
            w1_real = 1.0
            w1_imag = 0.0
            w2_real = 1.0
            w2_imag = 0.0
            w3_real = 1.0
            w3_imag = 0.0
        elif sign == -1:
            w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
            w1_imag = twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
            w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
            w2_imag = twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
            w3_real = twiddle3_b[twiddle3_o + 2 * (k - 1)]
            w3_imag = twiddle3_b[twiddle3_o + 2 * (k - 1) + 1]
        else:
            w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
            w1_imag = -twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
            w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
            w2_imag = -twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
            w3_real = twiddle3_b[twiddle3_o + 2 * (k - 1)]
            w3_imag = -twiddle3_b[twiddle3_o + 2 * (k - 1) + 1]
        for k1 in range(p_1):
            z0_real = in__b[in__o + 2 * istride * i]
            z0_imag = in__b[in__o + (2 * istride * i + 1)]
            z1_real = in__b[in__o + 2 * istride * (i + m)]
            z1_imag = in__b[in__o + (2 * istride * (i + m) + 1)]
            z2_real = in__b[in__o + 2 * istride * (i + 2 * m)]
            z2_imag = in__b[in__o + (2 * istride * (i + 2 * m) + 1)]
            z3_real = in__b[in__o + 2 * istride * (i + 3 * m)]
            z3_imag = in__b[in__o + (2 * istride * (i + 3 * m) + 1)]
            t1_real = z0_real + z2_real
            t1_imag = z0_imag + z2_imag
            t2_real = z1_real + z3_real
            t2_imag = z1_imag + z3_imag
            t3_real = z0_real - z2_real
            t3_imag = z0_imag - z2_imag
            t4_real = sign * (z1_real - z3_real)
            t4_imag = sign * (z1_imag - z3_imag)
            x0_real = t1_real + t2_real
            x0_imag = t1_imag + t2_imag
            x1_real = t3_real - t4_imag
            x1_imag = t3_imag + t4_real
            x2_real = t1_real - t2_real
            x2_imag = t1_imag - t2_imag
            x3_real = t3_real + t4_imag
            x3_imag = t3_imag - t4_real
            out_b[out_o + 2 * ostride * j] = x0_real
            out_b[out_o + (2 * ostride * j + 1)] = x0_imag
            out_b[out_o + 2 * ostride * (j + p_1)] = w1_real * x1_real - w1_imag * x1_imag
            out_b[out_o + (2 * ostride * (j + p_1) + 1)] = w1_real * x1_imag + w1_imag * x1_real
            out_b[out_o + 2 * ostride * (j + 2 * p_1)] = w2_real * x2_real - w2_imag * x2_imag
            out_b[out_o + (2 * ostride * (j + 2 * p_1) + 1)] = w2_real * x2_imag + w2_imag * x2_real
            out_b[out_o + 2 * ostride * (j + 3 * p_1)] = w3_real * x3_real - w3_imag * x3_imag
            out_b[out_o + (2 * ostride * (j + 3 * p_1) + 1)] = w3_real * x3_imag + w3_imag * x3_real
            i += 1
            j += 1
        j += jump
    return 0

def fft_complex_pass_5(in_, istride, out, ostride, sign, product, n, twiddle1, twiddle2, twiddle3, twiddle4):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle1_b, twiddle1_o = twiddle1 or _N
    twiddle2_b, twiddle2_o = twiddle2 or _N
    twiddle3_b, twiddle3_o = twiddle3 or _N
    twiddle4_b, twiddle4_o = twiddle4 or _N
    i = 0
    j = 0
    factor = 5
    m = n // factor
    q = n // product
    p_1 = product // factor
    jump = (factor - 1) * p_1 & 18446744073709551615
    sin_2pi_by_5 = _sin(1.2566370614359172)
    sin_2pi_by_10 = _sin(0.6283185307179586)
    for k in range(q):
        if k == 0:
            w1_real = 1.0
            w1_imag = 0.0
            w2_real = 1.0
            w2_imag = 0.0
            w3_real = 1.0
            w3_imag = 0.0
            w4_real = 1.0
            w4_imag = 0.0
        elif sign == -1:
            w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
            w1_imag = twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
            w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
            w2_imag = twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
            w3_real = twiddle3_b[twiddle3_o + 2 * (k - 1)]
            w3_imag = twiddle3_b[twiddle3_o + 2 * (k - 1) + 1]
            w4_real = twiddle4_b[twiddle4_o + 2 * (k - 1)]
            w4_imag = twiddle4_b[twiddle4_o + 2 * (k - 1) + 1]
        else:
            w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
            w1_imag = -twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
            w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
            w2_imag = -twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
            w3_real = twiddle3_b[twiddle3_o + 2 * (k - 1)]
            w3_imag = -twiddle3_b[twiddle3_o + 2 * (k - 1) + 1]
            w4_real = twiddle4_b[twiddle4_o + 2 * (k - 1)]
            w4_imag = -twiddle4_b[twiddle4_o + 2 * (k - 1) + 1]
        for k1 in range(p_1):
            z0_real = in__b[in__o + 2 * istride * i]
            z0_imag = in__b[in__o + (2 * istride * i + 1)]
            z1_real = in__b[in__o + 2 * istride * (i + m)]
            z1_imag = in__b[in__o + (2 * istride * (i + m) + 1)]
            z2_real = in__b[in__o + 2 * istride * (i + 2 * m)]
            z2_imag = in__b[in__o + (2 * istride * (i + 2 * m) + 1)]
            z3_real = in__b[in__o + 2 * istride * (i + 3 * m)]
            z3_imag = in__b[in__o + (2 * istride * (i + 3 * m) + 1)]
            z4_real = in__b[in__o + 2 * istride * (i + 4 * m)]
            z4_imag = in__b[in__o + (2 * istride * (i + 4 * m) + 1)]
            t1_real = z1_real + z4_real
            t1_imag = z1_imag + z4_imag
            t2_real = z2_real + z3_real
            t2_imag = z2_imag + z3_imag
            t3_real = z1_real - z4_real
            t3_imag = z1_imag - z4_imag
            t4_real = z2_real - z3_real
            t4_imag = z2_imag - z3_imag
            t5_real = t1_real + t2_real
            t5_imag = t1_imag + t2_imag
            t6_real = _sqrt(5.0) / 4.0 * (t1_real - t2_real)
            t6_imag = _sqrt(5.0) / 4.0 * (t1_imag - t2_imag)
            t7_real = z0_real - t5_real / 4.0
            t7_imag = z0_imag - t5_imag / 4.0
            t8_real = t7_real + t6_real
            t8_imag = t7_imag + t6_imag
            t9_real = t7_real - t6_real
            t9_imag = t7_imag - t6_imag
            t10_real = sign * (sin_2pi_by_5 * t3_real + sin_2pi_by_10 * t4_real)
            t10_imag = sign * (sin_2pi_by_5 * t3_imag + sin_2pi_by_10 * t4_imag)
            t11_real = sign * (sin_2pi_by_10 * t3_real - sin_2pi_by_5 * t4_real)
            t11_imag = sign * (sin_2pi_by_10 * t3_imag - sin_2pi_by_5 * t4_imag)
            x0_real = z0_real + t5_real
            x0_imag = z0_imag + t5_imag
            x1_real = t8_real - t10_imag
            x1_imag = t8_imag + t10_real
            x2_real = t9_real - t11_imag
            x2_imag = t9_imag + t11_real
            x3_real = t9_real + t11_imag
            x3_imag = t9_imag - t11_real
            x4_real = t8_real + t10_imag
            x4_imag = t8_imag - t10_real
            out_b[out_o + 2 * ostride * j] = x0_real
            out_b[out_o + (2 * ostride * j + 1)] = x0_imag
            out_b[out_o + 2 * ostride * (j + p_1)] = w1_real * x1_real - w1_imag * x1_imag
            out_b[out_o + (2 * ostride * (j + p_1) + 1)] = w1_real * x1_imag + w1_imag * x1_real
            out_b[out_o + 2 * ostride * (j + 2 * p_1)] = w2_real * x2_real - w2_imag * x2_imag
            out_b[out_o + (2 * ostride * (j + 2 * p_1) + 1)] = w2_real * x2_imag + w2_imag * x2_real
            out_b[out_o + 2 * ostride * (j + 3 * p_1)] = w3_real * x3_real - w3_imag * x3_imag
            out_b[out_o + (2 * ostride * (j + 3 * p_1) + 1)] = w3_real * x3_imag + w3_imag * x3_real
            out_b[out_o + 2 * ostride * (j + 4 * p_1)] = w4_real * x4_real - w4_imag * x4_imag
            out_b[out_o + (2 * ostride * (j + 4 * p_1) + 1)] = w4_real * x4_imag + w4_imag * x4_real
            i += 1
            j += 1
        j += jump
    return 0

def fft_complex_pass_6(in_, istride, out, ostride, sign, product, n, twiddle1, twiddle2, twiddle3, twiddle4, twiddle5):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle1_b, twiddle1_o = twiddle1 or _N
    twiddle2_b, twiddle2_o = twiddle2 or _N
    twiddle3_b, twiddle3_o = twiddle3 or _N
    twiddle4_b, twiddle4_o = twiddle4 or _N
    twiddle5_b, twiddle5_o = twiddle5 or _N
    i = 0
    j = 0
    factor = 6
    m = n // factor
    q = n // product
    p_1 = product // factor
    jump = (factor - 1) * p_1 & 18446744073709551615
    tau = _sqrt(3.0) / 2.0
    for k in range(q):
        if k == 0:
            w1_real = 1.0
            w1_imag = 0.0
            w2_real = 1.0
            w2_imag = 0.0
            w3_real = 1.0
            w3_imag = 0.0
            w4_real = 1.0
            w4_imag = 0.0
            w5_real = 1.0
            w5_imag = 0.0
        elif sign == -1:
            w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
            w1_imag = twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
            w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
            w2_imag = twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
            w3_real = twiddle3_b[twiddle3_o + 2 * (k - 1)]
            w3_imag = twiddle3_b[twiddle3_o + 2 * (k - 1) + 1]
            w4_real = twiddle4_b[twiddle4_o + 2 * (k - 1)]
            w4_imag = twiddle4_b[twiddle4_o + 2 * (k - 1) + 1]
            w5_real = twiddle5_b[twiddle5_o + 2 * (k - 1)]
            w5_imag = twiddle5_b[twiddle5_o + 2 * (k - 1) + 1]
        else:
            w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
            w1_imag = -twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
            w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
            w2_imag = -twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
            w3_real = twiddle3_b[twiddle3_o + 2 * (k - 1)]
            w3_imag = -twiddle3_b[twiddle3_o + 2 * (k - 1) + 1]
            w4_real = twiddle4_b[twiddle4_o + 2 * (k - 1)]
            w4_imag = -twiddle4_b[twiddle4_o + 2 * (k - 1) + 1]
            w5_real = twiddle5_b[twiddle5_o + 2 * (k - 1)]
            w5_imag = -twiddle5_b[twiddle5_o + 2 * (k - 1) + 1]
        for k1 in range(p_1):
            z0_real = in__b[in__o + 2 * istride * i]
            z0_imag = in__b[in__o + (2 * istride * i + 1)]
            z1_real = in__b[in__o + 2 * istride * (i + m)]
            z1_imag = in__b[in__o + (2 * istride * (i + m) + 1)]
            z2_real = in__b[in__o + 2 * istride * (i + 2 * m)]
            z2_imag = in__b[in__o + (2 * istride * (i + 2 * m) + 1)]
            z3_real = in__b[in__o + 2 * istride * (i + 3 * m)]
            z3_imag = in__b[in__o + (2 * istride * (i + 3 * m) + 1)]
            z4_real = in__b[in__o + 2 * istride * (i + 4 * m)]
            z4_imag = in__b[in__o + (2 * istride * (i + 4 * m) + 1)]
            z5_real = in__b[in__o + 2 * istride * (i + 5 * m)]
            z5_imag = in__b[in__o + (2 * istride * (i + 5 * m) + 1)]
            ta1_real = z2_real + z4_real
            ta1_imag = z2_imag + z4_imag
            ta2_real = z0_real - ta1_real / 2.0
            ta2_imag = z0_imag - ta1_imag / 2.0
            ta3_real = sign * tau * (z2_real - z4_real)
            ta3_imag = sign * tau * (z2_imag - z4_imag)
            a0_real = z0_real + ta1_real
            a0_imag = z0_imag + ta1_imag
            a1_real = ta2_real - ta3_imag
            a1_imag = ta2_imag + ta3_real
            a2_real = ta2_real + ta3_imag
            a2_imag = ta2_imag - ta3_real
            tb1_real = z5_real + z1_real
            tb1_imag = z5_imag + z1_imag
            tb2_real = z3_real - tb1_real / 2.0
            tb2_imag = z3_imag - tb1_imag / 2.0
            tb3_real = sign * tau * (z5_real - z1_real)
            tb3_imag = sign * tau * (z5_imag - z1_imag)
            b0_real = z3_real + tb1_real
            b0_imag = z3_imag + tb1_imag
            b1_real = tb2_real - tb3_imag
            b1_imag = tb2_imag + tb3_real
            b2_real = tb2_real + tb3_imag
            b2_imag = tb2_imag - tb3_real
            x0_real = a0_real + b0_real
            x0_imag = a0_imag + b0_imag
            x4_real = a1_real + b1_real
            x4_imag = a1_imag + b1_imag
            x2_real = a2_real + b2_real
            x2_imag = a2_imag + b2_imag
            x3_real = a0_real - b0_real
            x3_imag = a0_imag - b0_imag
            x1_real = a1_real - b1_real
            x1_imag = a1_imag - b1_imag
            x5_real = a2_real - b2_real
            x5_imag = a2_imag - b2_imag
            out_b[out_o + 2 * ostride * j] = x0_real
            out_b[out_o + (2 * ostride * j + 1)] = x0_imag
            out_b[out_o + 2 * ostride * (j + p_1)] = w1_real * x1_real - w1_imag * x1_imag
            out_b[out_o + (2 * ostride * (j + p_1) + 1)] = w1_real * x1_imag + w1_imag * x1_real
            out_b[out_o + 2 * ostride * (j + 2 * p_1)] = w2_real * x2_real - w2_imag * x2_imag
            out_b[out_o + (2 * ostride * (j + 2 * p_1) + 1)] = w2_real * x2_imag + w2_imag * x2_real
            out_b[out_o + 2 * ostride * (j + 3 * p_1)] = w3_real * x3_real - w3_imag * x3_imag
            out_b[out_o + (2 * ostride * (j + 3 * p_1) + 1)] = w3_real * x3_imag + w3_imag * x3_real
            out_b[out_o + 2 * ostride * (j + 4 * p_1)] = w4_real * x4_real - w4_imag * x4_imag
            out_b[out_o + (2 * ostride * (j + 4 * p_1) + 1)] = w4_real * x4_imag + w4_imag * x4_real
            out_b[out_o + 2 * ostride * (j + 5 * p_1)] = w5_real * x5_real - w5_imag * x5_imag
            out_b[out_o + (2 * ostride * (j + 5 * p_1) + 1)] = w5_real * x5_imag + w5_imag * x5_real
            i += 1
            j += 1
        j += jump
    return 0

def fft_complex_pass_7(in_, istride, out, ostride, sign, product, n, twiddle1, twiddle2, twiddle3, twiddle4, twiddle5, twiddle6):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle1_b, twiddle1_o = twiddle1 or _N
    twiddle2_b, twiddle2_o = twiddle2 or _N
    twiddle3_b, twiddle3_o = twiddle3 or _N
    twiddle4_b, twiddle4_o = twiddle4 or _N
    twiddle5_b, twiddle5_o = twiddle5 or _N
    twiddle6_b, twiddle6_o = twiddle6 or _N
    i = 0
    j = 0
    factor = 7
    m = n // factor
    q = n // product
    p_1 = product // factor
    jump = (factor - 1) * p_1 & 18446744073709551615
    c1 = _cos(0.8975979010256552)
    c2 = _cos(1.7951958020513104)
    c3 = _cos(2.6927937030769655)
    s1 = _sin(0.8975979010256552)
    s2 = _sin(1.7951958020513104)
    s3 = _sin(2.6927937030769655)
    for k in range(q):
        if k == 0:
            w1_real = 1.0
            w1_imag = 0.0
            w2_real = 1.0
            w2_imag = 0.0
            w3_real = 1.0
            w3_imag = 0.0
            w4_real = 1.0
            w4_imag = 0.0
            w5_real = 1.0
            w5_imag = 0.0
            w6_real = 1.0
            w6_imag = 0.0
        elif sign == -1:
            w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
            w1_imag = twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
            w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
            w2_imag = twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
            w3_real = twiddle3_b[twiddle3_o + 2 * (k - 1)]
            w3_imag = twiddle3_b[twiddle3_o + 2 * (k - 1) + 1]
            w4_real = twiddle4_b[twiddle4_o + 2 * (k - 1)]
            w4_imag = twiddle4_b[twiddle4_o + 2 * (k - 1) + 1]
            w5_real = twiddle5_b[twiddle5_o + 2 * (k - 1)]
            w5_imag = twiddle5_b[twiddle5_o + 2 * (k - 1) + 1]
            w6_real = twiddle6_b[twiddle6_o + 2 * (k - 1)]
            w6_imag = twiddle6_b[twiddle6_o + 2 * (k - 1) + 1]
        else:
            w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
            w1_imag = -twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
            w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
            w2_imag = -twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
            w3_real = twiddle3_b[twiddle3_o + 2 * (k - 1)]
            w3_imag = -twiddle3_b[twiddle3_o + 2 * (k - 1) + 1]
            w4_real = twiddle4_b[twiddle4_o + 2 * (k - 1)]
            w4_imag = -twiddle4_b[twiddle4_o + 2 * (k - 1) + 1]
            w5_real = twiddle5_b[twiddle5_o + 2 * (k - 1)]
            w5_imag = -twiddle5_b[twiddle5_o + 2 * (k - 1) + 1]
            w6_real = twiddle6_b[twiddle6_o + 2 * (k - 1)]
            w6_imag = -twiddle6_b[twiddle6_o + 2 * (k - 1) + 1]
        for k1 in range(p_1):
            z0_real = in__b[in__o + 2 * istride * i]
            z0_imag = in__b[in__o + (2 * istride * i + 1)]
            z1_real = in__b[in__o + 2 * istride * (i + m)]
            z1_imag = in__b[in__o + (2 * istride * (i + m) + 1)]
            z2_real = in__b[in__o + 2 * istride * (i + 2 * m)]
            z2_imag = in__b[in__o + (2 * istride * (i + 2 * m) + 1)]
            z3_real = in__b[in__o + 2 * istride * (i + 3 * m)]
            z3_imag = in__b[in__o + (2 * istride * (i + 3 * m) + 1)]
            z4_real = in__b[in__o + 2 * istride * (i + 4 * m)]
            z4_imag = in__b[in__o + (2 * istride * (i + 4 * m) + 1)]
            z5_real = in__b[in__o + 2 * istride * (i + 5 * m)]
            z5_imag = in__b[in__o + (2 * istride * (i + 5 * m) + 1)]
            z6_real = in__b[in__o + 2 * istride * (i + 6 * m)]
            z6_imag = in__b[in__o + (2 * istride * (i + 6 * m) + 1)]
            t0_real = z1_real + z6_real
            t0_imag = z1_imag + z6_imag
            t1_real = z1_real - z6_real
            t1_imag = z1_imag - z6_imag
            t2_real = z2_real + z5_real
            t2_imag = z2_imag + z5_imag
            t3_real = z2_real - z5_real
            t3_imag = z2_imag - z5_imag
            t4_real = z4_real + z3_real
            t4_imag = z4_imag + z3_imag
            t5_real = z4_real - z3_real
            t5_imag = z4_imag - z3_imag
            t6_real = t2_real + t0_real
            t6_imag = t2_imag + t0_imag
            t7_real = t5_real + t3_real
            t7_imag = t5_imag + t3_imag
            b0_real = z0_real + t6_real + t4_real
            b0_imag = z0_imag + t6_imag + t4_imag
            b1_real = ((c1 + c2 + c3) / 3.0 - 1.0) * (t6_real + t4_real)
            b1_imag = ((c1 + c2 + c3) / 3.0 - 1.0) * (t6_imag + t4_imag)
            b2_real = (2.0 * c1 - c2 - c3) / 3.0 * (t0_real - t4_real)
            b2_imag = (2.0 * c1 - c2 - c3) / 3.0 * (t0_imag - t4_imag)
            b3_real = (c1 - 2.0 * c2 + c3) / 3.0 * (t4_real - t2_real)
            b3_imag = (c1 - 2.0 * c2 + c3) / 3.0 * (t4_imag - t2_imag)
            b4_real = (c1 + c2 - 2.0 * c3) / 3.0 * (t2_real - t0_real)
            b4_imag = (c1 + c2 - 2.0 * c3) / 3.0 * (t2_imag - t0_imag)
            b5_real = -sign * ((s1 + s2 - s3) / 3.0) * (t7_real + t1_real)
            b5_imag = -sign * ((s1 + s2 - s3) / 3.0) * (t7_imag + t1_imag)
            b6_real = -sign * ((2.0 * s1 - s2 + s3) / 3.0) * (t1_real - t5_real)
            b6_imag = -sign * ((2.0 * s1 - s2 + s3) / 3.0) * (t1_imag - t5_imag)
            b7_real = -sign * ((s1 - 2.0 * s2 - s3) / 3.0) * (t5_real - t3_real)
            b7_imag = -sign * ((s1 - 2.0 * s2 - s3) / 3.0) * (t5_imag - t3_imag)
            b8_real = -sign * ((s1 + s2 + 2.0 * s3) / 3.0) * (t3_real - t1_real)
            b8_imag = -sign * ((s1 + s2 + 2.0 * s3) / 3.0) * (t3_imag - t1_imag)
            T0_real = b0_real + b1_real
            T0_imag = b0_imag + b1_imag
            T1_real = b2_real + b3_real
            T1_imag = b2_imag + b3_imag
            T2_real = b4_real - b3_real
            T2_imag = b4_imag - b3_imag
            T3_real = -b2_real - b4_real
            T3_imag = -b2_imag - b4_imag
            T4_real = b6_real + b7_real
            T4_imag = b6_imag + b7_imag
            T5_real = b8_real - b7_real
            T5_imag = b8_imag - b7_imag
            T6_real = -b8_real - b6_real
            T6_imag = -b8_imag - b6_imag
            T7_real = T0_real + T1_real
            T7_imag = T0_imag + T1_imag
            T8_real = T0_real + T2_real
            T8_imag = T0_imag + T2_imag
            T9_real = T0_real + T3_real
            T9_imag = T0_imag + T3_imag
            T10_real = T4_real + b5_real
            T10_imag = T4_imag + b5_imag
            T11_real = T5_real + b5_real
            T11_imag = T5_imag + b5_imag
            T12_real = T6_real + b5_real
            T12_imag = T6_imag + b5_imag
            x0_real = b0_real
            x0_imag = b0_imag
            x1_real = T7_real + T10_imag
            x1_imag = T7_imag - T10_real
            x2_real = T9_real + T12_imag
            x2_imag = T9_imag - T12_real
            x3_real = T8_real - T11_imag
            x3_imag = T8_imag + T11_real
            x4_real = T8_real + T11_imag
            x4_imag = T8_imag - T11_real
            x5_real = T9_real - T12_imag
            x5_imag = T9_imag + T12_real
            x6_real = T7_real - T10_imag
            x6_imag = T7_imag + T10_real
            out_b[out_o + 2 * ostride * j] = x0_real
            out_b[out_o + (2 * ostride * j + 1)] = x0_imag
            out_b[out_o + 2 * ostride * (j + p_1)] = w1_real * x1_real - w1_imag * x1_imag
            out_b[out_o + (2 * ostride * (j + p_1) + 1)] = w1_real * x1_imag + w1_imag * x1_real
            out_b[out_o + 2 * ostride * (j + 2 * p_1)] = w2_real * x2_real - w2_imag * x2_imag
            out_b[out_o + (2 * ostride * (j + 2 * p_1) + 1)] = w2_real * x2_imag + w2_imag * x2_real
            out_b[out_o + 2 * ostride * (j + 3 * p_1)] = w3_real * x3_real - w3_imag * x3_imag
            out_b[out_o + (2 * ostride * (j + 3 * p_1) + 1)] = w3_real * x3_imag + w3_imag * x3_real
            out_b[out_o + 2 * ostride * (j + 4 * p_1)] = w4_real * x4_real - w4_imag * x4_imag
            out_b[out_o + (2 * ostride * (j + 4 * p_1) + 1)] = w4_real * x4_imag + w4_imag * x4_real
            out_b[out_o + 2 * ostride * (j + 5 * p_1)] = w5_real * x5_real - w5_imag * x5_imag
            out_b[out_o + (2 * ostride * (j + 5 * p_1) + 1)] = w5_real * x5_imag + w5_imag * x5_real
            out_b[out_o + 2 * ostride * (j + 6 * p_1)] = w6_real * x6_real - w6_imag * x6_imag
            out_b[out_o + (2 * ostride * (j + 6 * p_1) + 1)] = w6_real * x6_imag + w6_imag * x6_real
            i += 1
            j += 1
        j += jump
    return 0

def fft_complex_pass_n(in_, istride, out, ostride, sign, factor, product, n, twiddle):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle_b, twiddle_o = twiddle or _N
    i = 0
    j = 0
    m = n // factor
    q = n // product
    p_1 = product // factor
    jump = (factor - 1) * p_1 & 18446744073709551615
    for i in range(m):
        out_b[out_o + 2 * ostride * i] = in__b[in__o + 2 * istride * i]
        out_b[out_o + (2 * ostride * i + 1)] = in__b[in__o + (2 * istride * i + 1)]
    else:
        i = max(0, m)
    for e in range(1, (factor - 1 & 18446744073709551615) // 2 + 1):
        for i in range(m):
            idx = i + e * m
            idxc = i + (factor - e) * m & 18446744073709551615
            out_b[out_o + 2 * ostride * idx] = in__b[in__o + 2 * istride * idx] + in__b[in__o + 2 * istride * idxc]
            out_b[out_o + (2 * ostride * idx + 1)] = in__b[in__o + (2 * istride * idx + 1)] + in__b[in__o + (2 * istride * idxc + 1)]
            out_b[out_o + 2 * ostride * idxc] = in__b[in__o + 2 * istride * idx] - in__b[in__o + 2 * istride * idxc]
            out_b[out_o + (2 * ostride * idxc + 1)] = in__b[in__o + (2 * istride * idx + 1)] - in__b[in__o + (2 * istride * idxc + 1)]
        else:
            i = max(0, m)
    for i in range(m):
        in__b[in__o + 2 * istride * i] = out_b[out_o + 2 * ostride * i]
        in__b[in__o + (2 * istride * i + 1)] = out_b[out_o + (2 * ostride * i + 1)]
    else:
        i = max(0, m)
    for e1 in range(1, (factor - 1 & 18446744073709551615) // 2 + 1):
        for i in range(m):
            in__b[in__o + 2 * istride * i] += out_b[out_o + 2 * ostride * (i + e1 * m)]
            in__b[in__o + (2 * istride * i + 1)] += out_b[out_o + (2 * ostride * (i + e1 * m) + 1)]
        else:
            i = max(0, m)
    for e in range(1, (factor - 1 & 18446744073709551615) // 2 + 1):
        idx = e * q
        idx_step = e * q
        em = e * m
        ecm = (factor - e) * m & 18446744073709551615
        for i in range(m):
            in__b[in__o + 2 * istride * (i + em)] = out_b[out_o + 2 * ostride * i]
            in__b[in__o + (2 * istride * (i + em) + 1)] = out_b[out_o + (2 * ostride * i + 1)]
            in__b[in__o + 2 * istride * (i + ecm)] = out_b[out_o + 2 * ostride * i]
            in__b[in__o + (2 * istride * (i + ecm) + 1)] = out_b[out_o + (2 * ostride * i + 1)]
        else:
            i = max(0, m)
        for e1 in range(1, (factor - 1 & 18446744073709551615) // 2 + 1):
            if idx == 0:
                w_real = 1.0
                w_imag = 0.0
            elif sign == -1:
                w_real = twiddle_b[twiddle_o + 2 * (idx - 1)]
                w_imag = twiddle_b[twiddle_o + 2 * (idx - 1) + 1]
            else:
                w_real = twiddle_b[twiddle_o + 2 * (idx - 1)]
                w_imag = -twiddle_b[twiddle_o + 2 * (idx - 1) + 1]
            for i in range(m):
                xp_real = out_b[out_o + 2 * ostride * (i + e1 * m)]
                xp_imag = out_b[out_o + (2 * ostride * (i + e1 * m) + 1)]
                xm_real = out_b[out_o + 2 * ostride * (i + (factor - e1) * m)]
                xm_imag = out_b[out_o + (2 * ostride * (i + (factor - e1) * m) + 1)]
                ap = w_real * xp_real
                am = w_imag * xm_imag
                sum_real = ap - am
                sumc_real = ap + am
                bp = w_real * xp_imag
                bm = w_imag * xm_real
                sum_imag = bp + bm
                sumc_imag = bp - bm
                in__b[in__o + 2 * istride * (i + em)] += sum_real
                in__b[in__o + (2 * istride * (i + em) + 1)] += sum_imag
                in__b[in__o + 2 * istride * (i + ecm)] += sumc_real
                in__b[in__o + (2 * istride * (i + ecm) + 1)] += sumc_imag
            else:
                i = max(0, m)
            idx += idx_step
            idx = idx % (factor * q)
    i = 0
    j = 0
    for k1 in range(p_1):
        out_b[out_o + 2 * ostride * k1] = in__b[in__o + 2 * istride * k1]
        out_b[out_o + (2 * ostride * k1 + 1)] = in__b[in__o + (2 * istride * k1 + 1)]
    for e1 in range(1, factor):
        for k1 in range(p_1):
            out_b[out_o + 2 * ostride * (k1 + e1 * p_1)] = in__b[in__o + 2 * istride * (k1 + e1 * m)]
            out_b[out_o + (2 * ostride * (k1 + e1 * p_1) + 1)] = in__b[in__o + (2 * istride * (k1 + e1 * m) + 1)]
    i = p_1
    j = product
    for k in range(1, q):
        for k1 in range(p_1):
            out_b[out_o + 2 * ostride * j] = in__b[in__o + 2 * istride * i]
            out_b[out_o + (2 * ostride * j + 1)] = in__b[in__o + (2 * istride * i + 1)]
            i += 1
            j += 1
        j += jump
    i = p_1
    j = product
    for k in range(1, q):
        for k1 in range(p_1):
            for e1 in range(1, factor):
                x_real = in__b[in__o + 2 * istride * (i + e1 * m)]
                x_imag = in__b[in__o + (2 * istride * (i + e1 * m) + 1)]
                if sign == -1:
                    w_real = twiddle_b[twiddle_o + 2 * ((e1 - 1) * q + k - 1)]
                    w_imag = twiddle_b[twiddle_o + 2 * ((e1 - 1) * q + k - 1) + 1]
                else:
                    w_real = twiddle_b[twiddle_o + 2 * ((e1 - 1) * q + k - 1)]
                    w_imag = -twiddle_b[twiddle_o + 2 * ((e1 - 1) * q + k - 1) + 1]
                out_b[out_o + 2 * ostride * (j + e1 * p_1)] = w_real * x_real - w_imag * x_imag
                out_b[out_o + (2 * ostride * (j + e1 * p_1) + 1)] = w_real * x_imag + w_imag * x_real
            i += 1
            j += 1
        j += jump
    return 0

def gsl_fft_complex_radix2_forward(data, stride, n):
    sign = -1
    status = gsl_fft_complex_radix2_transform(data, stride, n, sign)
    return status

def gsl_fft_complex_radix2_backward(data, stride, n):
    sign = 1
    status = gsl_fft_complex_radix2_transform(data, stride, n, sign)
    return status

def gsl_fft_complex_radix2_inverse(data, stride, n):
    data_b, data_o = data or _N
    sign = 1
    status = gsl_fft_complex_radix2_transform(data, stride, n, sign)
    if status:
        return status
    norm = 1.0 / n if n else _fdiv(1.0, n)
    for i in range(n):
        data_b[data_o + 2 * stride * i] *= norm
        data_b[data_o + (2 * stride * i + 1)] *= norm
    return status

def gsl_fft_complex_radix2_transform(data, stride, n, sign):
    data_b, data_o = data or _N
    logn = 0
    if n == 1:
        return 0
    result = fft_binary_logn(n)
    if result == -1:
        gsl_error('n is not a power of 2', 4)
        return 4
    else:
        logn = result & 18446744073709551615
    status = fft_complex_bitreverse_order(data, stride, n, logn)
    dual = 1
    for bit in range(logn):
        w_real = 1.0
        w_imag = 0.0
        theta = _fdiv(2.0 * sign * 3.141592653589793, 2.0 * float(dual))
        s = _sin(theta)
        t = _sin(theta / 2.0)
        s2 = 2.0 * t * t
        b = 0
        while b < n:
            i = b
            j = b + dual
            z1_real = data_b[data_o + 2 * stride * j]
            z1_imag = data_b[data_o + (2 * stride * j + 1)]
            wd_real = z1_real
            wd_imag = z1_imag
            data_b[data_o + 2 * stride * j] = data_b[data_o + 2 * stride * i] - wd_real
            data_b[data_o + (2 * stride * j + 1)] = data_b[data_o + (2 * stride * i + 1)] - wd_imag
            data_b[data_o + 2 * stride * i] += wd_real
            data_b[data_o + (2 * stride * i + 1)] += wd_imag
            b += 2 * dual
        for a in range(1, dual):
            tmp_real = w_real - s * w_imag - s2 * w_real
            tmp_imag = w_imag + s * w_real - s2 * w_imag
            w_real = tmp_real
            w_imag = tmp_imag
            b = 0
            while b < n:
                i = b + a
                j = b + a + dual
                z1_real = data_b[data_o + 2 * stride * j]
                z1_imag = data_b[data_o + (2 * stride * j + 1)]
                wd_real = w_real * z1_real - w_imag * z1_imag
                wd_imag = w_real * z1_imag + w_imag * z1_real
                data_b[data_o + 2 * stride * j] = data_b[data_o + 2 * stride * i] - wd_real
                data_b[data_o + (2 * stride * j + 1)] = data_b[data_o + (2 * stride * i + 1)] - wd_imag
                data_b[data_o + 2 * stride * i] += wd_real
                data_b[data_o + (2 * stride * i + 1)] += wd_imag
                b += 2 * dual
        dual = dual * 2
    return 0

def gsl_fft_complex_radix2_dif_forward(data, stride, n):
    sign = -1
    status = gsl_fft_complex_radix2_dif_transform(data, stride, n, sign)
    return status

def gsl_fft_complex_radix2_dif_backward(data, stride, n):
    sign = 1
    status = gsl_fft_complex_radix2_dif_transform(data, stride, n, sign)
    return status

def gsl_fft_complex_radix2_dif_inverse(data, stride, n):
    data_b, data_o = data or _N
    sign = 1
    status = gsl_fft_complex_radix2_dif_transform(data, stride, n, sign)
    if status:
        return status
    norm = 1.0 / n if n else _fdiv(1.0, n)
    for i in range(n):
        data_b[data_o + 2 * stride * i] *= norm
        data_b[data_o + (2 * stride * i + 1)] *= norm
    return status

def gsl_fft_complex_radix2_dif_transform(data, stride, n, sign):
    data_b, data_o = data or _N
    logn = 0
    if n == 1:
        return 0
    result = fft_binary_logn(n)
    if result == -1:
        gsl_error('n is not a power of 2', 4)
        return 4
    else:
        logn = result & 18446744073709551615
    dual = n // 2
    for bit in range(logn):
        w_real = 1.0
        w_imag = 0.0
        theta = _fdiv(2.0 * sign * 3.141592653589793, float(2 * dual))
        s = _sin(theta)
        t = _sin(theta / 2.0)
        s2 = 2.0 * t * t
        for b in range(dual):
            a = 0
            while a < n:
                i = b + a
                j = b + a + dual
                t1_real = data_b[data_o + 2 * stride * i] + data_b[data_o + 2 * stride * j]
                t1_imag = data_b[data_o + (2 * stride * i + 1)] + data_b[data_o + (2 * stride * j + 1)]
                t2_real = data_b[data_o + 2 * stride * i] - data_b[data_o + 2 * stride * j]
                t2_imag = data_b[data_o + (2 * stride * i + 1)] - data_b[data_o + (2 * stride * j + 1)]
                data_b[data_o + 2 * stride * i] = t1_real
                data_b[data_o + (2 * stride * i + 1)] = t1_imag
                data_b[data_o + 2 * stride * j] = w_real * t2_real - w_imag * t2_imag
                data_b[data_o + (2 * stride * j + 1)] = w_real * t2_imag + w_imag * t2_real
                a += 2 * dual
            tmp_real = w_real - s * w_imag - s2 * w_real
            tmp_imag = w_imag + s * w_real - s2 * w_imag
            w_real = tmp_real
            w_imag = tmp_imag
        dual = dual // 2
    status = fft_complex_bitreverse_order(data, stride, n, logn)
    return 0

def gsl_fft_halfcomplex_wavetable_alloc(n):
    n_factors = [0]
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return None
    wavetable = gsl_fft_halfcomplex_wavetable()
    if wavetable is None:
        gsl_error('failed to allocate struct', 8)
        return None
    wavetable.trig = ([0.0] * (2 * n), 0)
    if wavetable.trig is None:
        gsl_error('failed to allocate trigonometric lookup table', 8)
        return None
    wavetable.n = n
    status = fft_halfcomplex_factorize(n, (n_factors, 0), (wavetable.factor, 0))
    if status:
        gsl_error('factorization failed', 6)
        return None
    wavetable.nf = n_factors[0]
    d_theta = _fdiv(6.283185307179586, float(n))
    t = 0
    product = 1
    i = 0
    while i < n_factors[0]:
        factor = wavetable.factor[i]
        wavetable.twiddle[i] = (wavetable.trig[0], wavetable.trig[1] + 2 * t)
        product_1 = product
        product *= factor
        q = n // product
        for j in range(1, factor):
            m = 0
            for k in range(1, (q + 1) // 2):
                m = m + j * product_1
                m = m % n
                theta = d_theta * m
                wavetable.trig[0][wavetable.trig[1] + 2 * t] = _cos(theta)
                wavetable.trig[0][wavetable.trig[1] + 2 * t + 1] = _sin(theta)
                t += 1
        i += 1
    if t > n // 2:
        gsl_error('overflowed trigonometric lookup table', 7)
        return None
    return wavetable

def gsl_fft_halfcomplex_wavetable_free(wavetable):
    if not wavetable is not None:
        return
    wavetable.trig = ([0.0, 0.0], 0)

def gsl_fft_halfcomplex_backward(data, stride, n, wavetable, work):
    status = gsl_fft_halfcomplex_transform(data, stride, n, wavetable, work)
    return status

def gsl_fft_halfcomplex_inverse(data, stride, n, wavetable, work):
    data_b, data_o = data or _N
    status = gsl_fft_halfcomplex_transform(data, stride, n, wavetable, work)
    if status:
        return status
    norm = 1.0 / n if n else _fdiv(1.0, n)
    for i in range(n):
        data_b[data_o + stride * i] *= norm
    return status

def gsl_fft_halfcomplex_transform(data, stride, n, wavetable, work):
    data_b, data_o = data or _N
    scratch = work.scratch
    scratch_b, scratch_o = scratch or _N
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return 1
    if n == 1:
        return 0
    if n != wavetable.n:
        gsl_error('wavetable does not match length of data', 4)
        return 4
    if n != work.n:
        gsl_error('workspace does not match length of data', 4)
        return 4
    nf = wavetable.nf
    product = 1
    state = 0
    for i in range(nf):
        factor = wavetable.factor[i]
        product_1 = product
        product *= factor
        q = n // product
        tskip = _i32((q + 1) // 2 - 1)
        if state == 0:
            in_ = data
            istride = stride
            out = scratch
            ostride = 1
            state = 1
        else:
            in_ = scratch
            istride = 1
            out = data
            ostride = stride
            state = 0
        if factor == 2:
            twiddle1 = wavetable.twiddle[i]
            fft_halfcomplex_pass_2(in_, istride, out, ostride, product, n, twiddle1)
        elif factor == 3:
            twiddle1 = wavetable.twiddle[i]
            twiddle2 = (twiddle1[0], twiddle1[1] + 2 * tskip)
            fft_halfcomplex_pass_3(in_, istride, out, ostride, product, n, twiddle1, twiddle2)
        elif factor == 4:
            twiddle1 = wavetable.twiddle[i]
            twiddle2 = (twiddle1[0], twiddle1[1] + 2 * tskip)
            twiddle3 = (twiddle2[0], twiddle2[1] + 2 * tskip)
            fft_halfcomplex_pass_4(in_, istride, out, ostride, product, n, twiddle1, twiddle2, twiddle3)
        elif factor == 5:
            twiddle1 = wavetable.twiddle[i]
            twiddle2 = (twiddle1[0], twiddle1[1] + 2 * tskip)
            twiddle3 = (twiddle2[0], twiddle2[1] + 2 * tskip)
            twiddle4 = (twiddle3[0], twiddle3[1] + 2 * tskip)
            fft_halfcomplex_pass_5(in_, istride, out, ostride, product, n, twiddle1, twiddle2, twiddle3, twiddle4)
        else:
            twiddle1 = wavetable.twiddle[i]
            fft_halfcomplex_pass_n(in_, istride, out, ostride, factor, product, n, twiddle1)
    if state == 1:
        for i in range(n):
            data_b[data_o + stride * i] = scratch_b[scratch_o + i]
    return 0

def fft_halfcomplex_pass_2(in_, istride, out, ostride, product, n, twiddle):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle_b, twiddle_o = twiddle or _N
    i = 0
    j = 0
    factor = 2
    m = n // factor
    q = n // product
    product_1 = product // factor
    jump = (factor - 1) * q & 18446744073709551615
    for k1 in range(product_1):
        r0 = in__b[in__o + istride * (2 * k1 * q)]
        r1 = in__b[in__o + istride * (2 * k1 * q + 2 * q - 1)]
        s0 = r0 + r1
        s1 = r0 - r1
        out_b[out_o + ostride * (q * k1)] = s0
        out_b[out_o + ostride * (q * k1 + m)] = s1
    if q == 1:
        return
    for k in range(1, (q + 1) // 2):
        w_real = twiddle_b[twiddle_o + 2 * (k - 1)]
        w_imag = twiddle_b[twiddle_o + 2 * (k - 1) + 1]
        for k1 in range(product_1):
            from0 = 2 * k1 * q + 2 * k - 1 & 18446744073709551615
            from1 = 2 * k1 * q - 2 * k + 2 * q - 1 & 18446744073709551615
            z0_real = in__b[in__o + istride * from0]
            z0_imag = in__b[in__o + istride * (from0 + 1)]
            z1_real = in__b[in__o + istride * from1]
            z1_imag = in__b[in__o + istride * (from1 + 1)]
            x0_real = z0_real + z1_real
            x0_imag = z0_imag - z1_imag
            x1_real = z0_real - z1_real
            x1_imag = z0_imag + z1_imag
            to0 = k1 * q + 2 * k - 1 & 18446744073709551615
            to1 = to0 + m
            out_b[out_o + ostride * to0] = x0_real
            out_b[out_o + ostride * (to0 + 1)] = x0_imag
            out_b[out_o + ostride * to1] = w_real * x1_real - w_imag * x1_imag
            out_b[out_o + ostride * (to1 + 1)] = w_imag * x1_real + w_real * x1_imag
    if q % 2 == 1:
        return
    for k1 in range(product_1):
        from0 = 2 * k1 * q + q - 1 & 18446744073709551615
        to0 = k1 * q + q - 1 & 18446744073709551615
        to1 = to0 + m
        out_b[out_o + ostride * to0] = 2.0 * in__b[in__o + istride * from0]
        out_b[out_o + ostride * to1] = -2.0 * in__b[in__o + istride * (from0 + 1)]
    return

def fft_halfcomplex_pass_3(in_, istride, out, ostride, product, n, twiddle1, twiddle2):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle1_b, twiddle1_o = twiddle1 or _N
    twiddle2_b, twiddle2_o = twiddle2 or _N
    tau = _sqrt(3.0) / 2.0
    i = 0
    j = 0
    factor = 3
    m = n // factor
    q = n // product
    product_1 = product // factor
    jump = (factor - 1) * q & 18446744073709551615
    for k1 in range(product_1):
        from0 = 3 * k1 * q
        from1 = from0 + 2 * q - 1 & 18446744073709551615
        z0_real = in__b[in__o + istride * from0]
        z1_real = in__b[in__o + istride * from1]
        z1_imag = in__b[in__o + istride * (from1 + 1)]
        t1_real = 2.0 * z1_real
        t2_real = z0_real - z1_real
        t3_imag = 2.0 * tau * z1_imag
        to0 = q * k1
        to1 = to0 + m
        to2 = to1 + m
        out_b[out_o + ostride * to0] = z0_real + t1_real
        out_b[out_o + ostride * to1] = t2_real - t3_imag
        out_b[out_o + ostride * to2] = t2_real + t3_imag
    if q == 1:
        return
    for k in range(1, (q + 1) // 2):
        w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
        w1_imag = twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
        w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
        w2_imag = twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
        for k1 in range(product_1):
            from0 = 3 * k1 * q + 2 * k - 1 & 18446744073709551615
            from1 = from0 + 2 * q
            from2 = 3 * k1 * q - 2 * k + 2 * q - 1 & 18446744073709551615
            z0_real = in__b[in__o + istride * from0]
            z0_imag = in__b[in__o + istride * (from0 + 1)]
            z1_real = in__b[in__o + istride * from1]
            z1_imag = in__b[in__o + istride * (from1 + 1)]
            z2_real = in__b[in__o + istride * from2]
            z2_imag = -in__b[in__o + istride * (from2 + 1)]
            t1_real = z1_real + z2_real
            t1_imag = z1_imag + z2_imag
            t2_real = z0_real - t1_real / 2.0
            t2_imag = z0_imag - t1_imag / 2.0
            t3_real = tau * (z1_real - z2_real)
            t3_imag = tau * (z1_imag - z2_imag)
            x0_real = z0_real + t1_real
            x0_imag = z0_imag + t1_imag
            x1_real = t2_real - t3_imag
            x1_imag = t2_imag + t3_real
            x2_real = t2_real + t3_imag
            x2_imag = t2_imag - t3_real
            to0 = k1 * q + 2 * k - 1 & 18446744073709551615
            to1 = to0 + m
            to2 = to1 + m
            out_b[out_o + ostride * to0] = x0_real
            out_b[out_o + ostride * (to0 + 1)] = x0_imag
            out_b[out_o + ostride * to1] = w1_real * x1_real - w1_imag * x1_imag
            out_b[out_o + ostride * (to1 + 1)] = w1_imag * x1_real + w1_real * x1_imag
            out_b[out_o + ostride * to2] = w2_real * x2_real - w2_imag * x2_imag
            out_b[out_o + ostride * (to2 + 1)] = w2_imag * x2_real + w2_real * x2_imag
    if q % 2 == 1:
        return
    for k1 in range(product_1):
        from0 = 3 * k1 * q + q - 1 & 18446744073709551615
        from1 = from0 + 2 * q
        z0_real = in__b[in__o + istride * from0]
        z0_imag = in__b[in__o + istride * (from0 + 1)]
        z1_real = in__b[in__o + istride * from1]
        t1_real = z0_real - z1_real
        t2_real = 2.0 * tau * z0_imag
        x0_real = 2.0 * z0_real + z1_real
        x1_real = t1_real - t2_real
        x2_real = -t1_real - t2_real
        to0 = k1 * q + q - 1 & 18446744073709551615
        to1 = to0 + m
        to2 = to1 + m
        out_b[out_o + ostride * to0] = x0_real
        out_b[out_o + ostride * to1] = x1_real
        out_b[out_o + ostride * to2] = x2_real
    return

def fft_halfcomplex_pass_4(in_, istride, out, ostride, product, n, twiddle1, twiddle2, twiddle3):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle1_b, twiddle1_o = twiddle1 or _N
    twiddle2_b, twiddle2_o = twiddle2 or _N
    twiddle3_b, twiddle3_o = twiddle3 or _N
    i = 0
    j = 0
    factor = 4
    m = n // factor
    q = n // product
    product_1 = product // factor
    jump = (factor - 1) * q & 18446744073709551615
    for k1 in range(product_1):
        from0 = 4 * k1 * q
        from1 = from0 + 2 * q - 1 & 18446744073709551615
        from2 = from1 + 2 * q
        z0_real = in__b[in__o + istride * from0]
        z1_real = in__b[in__o + istride * from1]
        z1_imag = in__b[in__o + istride * (from1 + 1)]
        z2_real = in__b[in__o + istride * from2]
        t1_real = z0_real + z2_real
        t2_real = 2.0 * z1_real
        t3_real = z0_real - z2_real
        t4_imag = 2.0 * z1_imag
        to0 = q * k1
        to1 = to0 + m
        to2 = to1 + m
        to3 = to2 + m
        out_b[out_o + ostride * to0] = t1_real + t2_real
        out_b[out_o + ostride * to1] = t3_real - t4_imag
        out_b[out_o + ostride * to2] = t1_real - t2_real
        out_b[out_o + ostride * to3] = t3_real + t4_imag
    if q == 1:
        return
    for k in range(1, (q + 1) // 2):
        w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
        w1_imag = twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
        w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
        w2_imag = twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
        w3_real = twiddle3_b[twiddle3_o + 2 * (k - 1)]
        w3_imag = twiddle3_b[twiddle3_o + 2 * (k - 1) + 1]
        for k1 in range(product_1):
            from0 = 4 * k1 * q + 2 * k - 1 & 18446744073709551615
            from1 = from0 + 2 * q
            from2 = 4 * k1 * q - 2 * k + 2 * q - 1 & 18446744073709551615
            from3 = from2 + 2 * q
            z0_real = in__b[in__o + istride * from0]
            z0_imag = in__b[in__o + istride * (from0 + 1)]
            z1_real = in__b[in__o + istride * from1]
            z1_imag = in__b[in__o + istride * (from1 + 1)]
            z2_real = in__b[in__o + istride * from3]
            z2_imag = -in__b[in__o + istride * (from3 + 1)]
            z3_real = in__b[in__o + istride * from2]
            z3_imag = -in__b[in__o + istride * (from2 + 1)]
            t1_real = z0_real + z2_real
            t1_imag = z0_imag + z2_imag
            t2_real = z1_real + z3_real
            t2_imag = z1_imag + z3_imag
            t3_real = z0_real - z2_real
            t3_imag = z0_imag - z2_imag
            t4_real = z1_real - z3_real
            t4_imag = z1_imag - z3_imag
            x0_real = t1_real + t2_real
            x0_imag = t1_imag + t2_imag
            x1_real = t3_real - t4_imag
            x1_imag = t3_imag + t4_real
            x2_real = t1_real - t2_real
            x2_imag = t1_imag - t2_imag
            x3_real = t3_real + t4_imag
            x3_imag = t3_imag - t4_real
            to0 = k1 * q + 2 * k - 1 & 18446744073709551615
            to1 = to0 + m
            to2 = to1 + m
            to3 = to2 + m
            out_b[out_o + ostride * to0] = x0_real
            out_b[out_o + ostride * (to0 + 1)] = x0_imag
            out_b[out_o + ostride * to1] = w1_real * x1_real - w1_imag * x1_imag
            out_b[out_o + ostride * (to1 + 1)] = w1_imag * x1_real + w1_real * x1_imag
            out_b[out_o + ostride * to2] = w2_real * x2_real - w2_imag * x2_imag
            out_b[out_o + ostride * (to2 + 1)] = w2_imag * x2_real + w2_real * x2_imag
            out_b[out_o + ostride * to3] = w3_real * x3_real - w3_imag * x3_imag
            out_b[out_o + ostride * (to3 + 1)] = w3_real * x3_imag + w3_imag * x3_real
    if q % 2 == 1:
        return
    for k1 in range(product_1):
        from0 = 4 * k1 * q + q - 1 & 18446744073709551615
        from1 = from0 + 2 * q
        z0_real = in__b[in__o + istride * from0]
        z0_imag = in__b[in__o + istride * (from0 + 1)]
        z1_real = in__b[in__o + istride * from1]
        z1_imag = in__b[in__o + istride * (from1 + 1)]
        t1_real = _sqrt(2.0) * (z0_imag + z1_imag)
        t2_real = _sqrt(2.0) * (z0_real - z1_real)
        x0_real = 2.0 * (z0_real + z1_real)
        x1_real = t2_real - t1_real
        x2_real = 2.0 * (z1_imag - z0_imag)
        x3_real = -(t2_real + t1_real)
        to0 = k1 * q + q - 1 & 18446744073709551615
        to1 = to0 + m
        to2 = to1 + m
        to3 = to2 + m
        out_b[out_o + ostride * to0] = x0_real
        out_b[out_o + ostride * to1] = x1_real
        out_b[out_o + ostride * to2] = x2_real
        out_b[out_o + ostride * to3] = x3_real
    return

def fft_halfcomplex_pass_5(in_, istride, out, ostride, product, n, twiddle1, twiddle2, twiddle3, twiddle4):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle1_b, twiddle1_o = twiddle1 or _N
    twiddle2_b, twiddle2_o = twiddle2 or _N
    twiddle3_b, twiddle3_o = twiddle3 or _N
    twiddle4_b, twiddle4_o = twiddle4 or _N
    sina = _sin(1.2566370614359172)
    sinb = _sin(0.6283185307179586)
    i = 0
    j = 0
    factor = 5
    m = n // factor
    q = n // product
    product_1 = product // factor
    jump = (factor - 1) * q & 18446744073709551615
    for k1 in range(product_1):
        from0 = 5 * k1 * q
        from1 = from0 + 2 * q - 1 & 18446744073709551615
        from2 = from1 + 2 * q
        z0_real = in__b[in__o + istride * from0]
        z1_real = in__b[in__o + istride * from1]
        z1_imag = in__b[in__o + istride * (from1 + 1)]
        z2_real = in__b[in__o + istride * from2]
        z2_imag = in__b[in__o + istride * (from2 + 1)]
        t1_real = 2.0 * (z1_real + z2_real)
        t2_real = 2.0 * (_sqrt(5.0) / 4.0) * (z1_real - z2_real)
        t3_real = z0_real - t1_real / 4.0
        t4_real = t2_real + t3_real
        t5_real = -t2_real + t3_real
        t6_imag = 2.0 * (sina * z1_imag + sinb * z2_imag)
        t7_imag = 2.0 * (sinb * z1_imag - sina * z2_imag)
        x0_real = z0_real + t1_real
        x1_real = t4_real - t6_imag
        x2_real = t5_real - t7_imag
        x3_real = t5_real + t7_imag
        x4_real = t4_real + t6_imag
        to0 = q * k1
        to1 = to0 + m
        to2 = to1 + m
        to3 = to2 + m
        to4 = to3 + m
        out_b[out_o + ostride * to0] = x0_real
        out_b[out_o + ostride * to1] = x1_real
        out_b[out_o + ostride * to2] = x2_real
        out_b[out_o + ostride * to3] = x3_real
        out_b[out_o + ostride * to4] = x4_real
    if q == 1:
        return
    for k in range(1, (q + 1) // 2):
        w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
        w1_imag = twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
        w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
        w2_imag = twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
        w3_real = twiddle3_b[twiddle3_o + 2 * (k - 1)]
        w3_imag = twiddle3_b[twiddle3_o + 2 * (k - 1) + 1]
        w4_real = twiddle4_b[twiddle4_o + 2 * (k - 1)]
        w4_imag = twiddle4_b[twiddle4_o + 2 * (k - 1) + 1]
        for k1 in range(product_1):
            from0 = 5 * k1 * q + 2 * k - 1 & 18446744073709551615
            from1 = from0 + 2 * q
            from2 = from1 + 2 * q
            from3 = 5 * k1 * q - 2 * k + 2 * q - 1 & 18446744073709551615
            from4 = from3 + 2 * q
            z0_real = in__b[in__o + istride * from0]
            z0_imag = in__b[in__o + istride * (from0 + 1)]
            z1_real = in__b[in__o + istride * from1]
            z1_imag = in__b[in__o + istride * (from1 + 1)]
            z2_real = in__b[in__o + istride * from2]
            z2_imag = in__b[in__o + istride * (from2 + 1)]
            z3_real = in__b[in__o + istride * from4]
            z3_imag = -in__b[in__o + istride * (from4 + 1)]
            z4_real = in__b[in__o + istride * from3]
            z4_imag = -in__b[in__o + istride * (from3 + 1)]
            t1_real = z1_real + z4_real
            t1_imag = z1_imag + z4_imag
            t2_real = z2_real + z3_real
            t2_imag = z2_imag + z3_imag
            t3_real = z1_real - z4_real
            t3_imag = z1_imag - z4_imag
            t4_real = z2_real - z3_real
            t4_imag = z2_imag - z3_imag
            t5_real = t1_real + t2_real
            t5_imag = t1_imag + t2_imag
            t6_real = _sqrt(5.0) / 4.0 * (t1_real - t2_real)
            t6_imag = _sqrt(5.0) / 4.0 * (t1_imag - t2_imag)
            t7_real = z0_real - t5_real / 4.0
            t7_imag = z0_imag - t5_imag / 4.0
            t8_real = t7_real + t6_real
            t8_imag = t7_imag + t6_imag
            t9_real = t7_real - t6_real
            t9_imag = t7_imag - t6_imag
            t10_real = sina * t3_real + sinb * t4_real
            t10_imag = sina * t3_imag + sinb * t4_imag
            t11_real = sinb * t3_real - sina * t4_real
            t11_imag = sinb * t3_imag - sina * t4_imag
            x0_real = z0_real + t5_real
            x0_imag = z0_imag + t5_imag
            x1_real = t8_real - t10_imag
            x1_imag = t8_imag + t10_real
            x2_real = t9_real - t11_imag
            x2_imag = t9_imag + t11_real
            x3_real = t9_real + t11_imag
            x3_imag = t9_imag - t11_real
            x4_real = t8_real + t10_imag
            x4_imag = t8_imag - t10_real
            to0 = k1 * q + 2 * k - 1 & 18446744073709551615
            to1 = to0 + m
            to2 = to1 + m
            to3 = to2 + m
            to4 = to3 + m
            out_b[out_o + ostride * to0] = x0_real
            out_b[out_o + ostride * (to0 + 1)] = x0_imag
            out_b[out_o + ostride * to1] = w1_real * x1_real - w1_imag * x1_imag
            out_b[out_o + ostride * (to1 + 1)] = w1_real * x1_imag + w1_imag * x1_real
            out_b[out_o + ostride * to2] = w2_real * x2_real - w2_imag * x2_imag
            out_b[out_o + ostride * (to2 + 1)] = w2_real * x2_imag + w2_imag * x2_real
            out_b[out_o + ostride * to3] = w3_real * x3_real - w3_imag * x3_imag
            out_b[out_o + ostride * (to3 + 1)] = w3_real * x3_imag + w3_imag * x3_real
            out_b[out_o + ostride * to4] = w4_real * x4_real - w4_imag * x4_imag
            out_b[out_o + ostride * (to4 + 1)] = w4_real * x4_imag + w4_imag * x4_real
    if q % 2 == 1:
        return
    for k1 in range(product_1):
        from0 = 5 * k1 * q + q - 1 & 18446744073709551615
        from1 = from0 + 2 * q
        from2 = from1 + 2 * q
        z0_real = 2.0 * in__b[in__o + istride * from0]
        z0_imag = 2.0 * in__b[in__o + istride * (from0 + 1)]
        z1_real = 2.0 * in__b[in__o + istride * from1]
        z1_imag = 2.0 * in__b[in__o + istride * (from1 + 1)]
        z2_real = in__b[in__o + istride * from2]
        t1_real = z0_real + z1_real
        t2_real = t1_real / 4.0 - z2_real
        t3_real = _sqrt(5.0) / 4.0 * (z0_real - z1_real)
        t4_real = sinb * z0_imag + sina * z1_imag
        t5_real = sina * z0_imag - sinb * z1_imag
        t6_real = t3_real + t2_real
        t7_real = t3_real - t2_real
        x0_real = t1_real + z2_real
        x1_real = t6_real - t4_real
        x2_real = t7_real - t5_real
        x3_real = -t7_real - t5_real
        x4_real = -t6_real - t4_real
        to0 = k1 * q + q - 1 & 18446744073709551615
        to1 = to0 + m
        to2 = to1 + m
        to3 = to2 + m
        to4 = to3 + m
        out_b[out_o + ostride * to0] = x0_real
        out_b[out_o + ostride * to1] = x1_real
        out_b[out_o + ostride * to2] = x2_real
        out_b[out_o + ostride * to3] = x3_real
        out_b[out_o + ostride * to4] = x4_real
    return

def fft_halfcomplex_pass_n(in_, istride, out, ostride, factor, product, n, twiddle):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle_b, twiddle_o = twiddle or _N
    m = n // factor
    q = n // product
    product_1 = product // factor
    d_theta = _fdiv(6.283185307179586, float(factor))
    cos_d_theta = _cos(d_theta)
    sin_d_theta = _sin(d_theta)
    for k1 in range(product_1):
        dw_real = 1.0
        dw_imag = 0.0
        for e1 in range(factor):
            sum_real = 0.0
            w_real = 1.0
            w_imag = 0.0
            if e1 > 0:
                tmp_real = dw_real * cos_d_theta - dw_imag * sin_d_theta
                tmp_imag = dw_real * sin_d_theta + dw_imag * cos_d_theta
                dw_real = tmp_real
                dw_imag = tmp_imag
            e2 = 0
            while e2 <= factor - e2 & 18446744073709551615:
                if e2 > 0:
                    tmp_real = dw_real * w_real - dw_imag * w_imag
                    tmp_imag = dw_real * w_imag + dw_imag * w_real
                    w_real = tmp_real
                    w_imag = tmp_imag
                if e2 == 0:
                    from_idx = factor * k1 * q
                    z_real = in__b[in__o + istride * from_idx]
                    z_imag = 0.0
                    sum_real += w_real * z_real - w_imag * z_imag
                elif e2 == factor - e2 & 18446744073709551615:
                    from_idx = factor * q * k1 + 2 * e2 * q - 1 & 18446744073709551615
                    z_real = in__b[in__o + istride * from_idx]
                    z_imag = 0.0
                    sum_real += w_real * z_real
                else:
                    from_idx = factor * q * k1 + 2 * e2 * q - 1 & 18446744073709551615
                    z_real = in__b[in__o + istride * from_idx]
                    z_imag = in__b[in__o + istride * (from_idx + 1)]
                    sum_real += 2.0 * (w_real * z_real - w_imag * z_imag)
                e2 += 1
            to_idx = q * k1 + e1 * m
            out_b[out_o + ostride * to_idx] = sum_real
    if q == 1:
        return
    for k in range(1, (q + 1) // 2):
        for k1 in range(product_1):
            dw_real = 1.0
            dw_imag = 0.0
            for e1 in range(factor):
                sum_real = 0.0
                sum_imag = 0.0
                w_real = 1.0
                w_imag = 0.0
                if e1 > 0:
                    t_real = dw_real * cos_d_theta - dw_imag * sin_d_theta
                    t_imag = dw_real * sin_d_theta + dw_imag * cos_d_theta
                    dw_real = t_real
                    dw_imag = t_imag
                for e2 in range(factor):
                    if e2 > 0:
                        tmp_real = dw_real * w_real - dw_imag * w_imag
                        tmp_imag = dw_real * w_imag + dw_imag * w_real
                        w_real = tmp_real
                        w_imag = tmp_imag
                    if e2 < factor - e2 & 18446744073709551615:
                        from0 = factor * k1 * q + 2 * k + 2 * e2 * q - 1 & 18446744073709551615
                        z_real = in__b[in__o + istride * from0]
                        z_imag = in__b[in__o + istride * (from0 + 1)]
                    else:
                        from0 = factor * k1 * q - 2 * k + 2 * (factor - e2) * q - 1 & 18446744073709551615
                        z_real = in__b[in__o + istride * from0]
                        z_imag = -in__b[in__o + istride * (from0 + 1)]
                    sum_real += w_real * z_real - w_imag * z_imag
                    sum_imag += w_real * z_imag + w_imag * z_real
                if k == 0 or e1 == 0:
                    w_real = 1.0
                    w_imag = 0.0
                else:
                    tskip = (q + 1) // 2 - 1 & 18446744073709551615
                    w_real = twiddle_b[twiddle_o + 2 * (k - 1 + tskip * (e1 - 1))]
                    w_imag = twiddle_b[twiddle_o + 2 * (k - 1 + tskip * (e1 - 1)) + 1]
                to0 = k1 * q + 2 * k + e1 * m - 1 & 18446744073709551615
                out_b[out_o + ostride * to0] = w_real * sum_real - w_imag * sum_imag
                out_b[out_o + ostride * (to0 + 1)] = w_real * sum_imag + w_imag * sum_real
    if q % 2 == 1:
        return
    tw_arg = _fdiv(3.141592653589793, float(factor))
    cos_tw_arg = _cos(tw_arg)
    sin_tw_arg = _sin(tw_arg)
    for k1 in range(product_1):
        dw_real = 1.0
        dw_imag = 0.0
        tw_real = 1.0
        tw_imag = 0.0
        for e1 in range(factor):
            sum_real = 0.0
            if e1 > 0:
                tmp_real = tw_real * cos_tw_arg - tw_imag * sin_tw_arg
                tmp_imag = tw_real * sin_tw_arg + tw_imag * cos_tw_arg
                tw_real = tmp_real
                tw_imag = tmp_imag
            w_real = tw_real
            w_imag = tw_imag
            if e1 > 0:
                t_real = dw_real * cos_d_theta - dw_imag * sin_d_theta
                t_imag = dw_real * sin_d_theta + dw_imag * cos_d_theta
                dw_real = t_real
                dw_imag = t_imag
            e2 = 0
            while e2 <= factor - e2 - 1 & 18446744073709551615:
                if e2 > 0:
                    tmp_real = dw_real * w_real - dw_imag * w_imag
                    tmp_imag = dw_real * w_imag + dw_imag * w_real
                    w_real = tmp_real
                    w_imag = tmp_imag
                if e2 == factor - e2 - 1 & 18446744073709551615:
                    from0 = factor * k1 * q + q + 2 * e2 * q - 1 & 18446744073709551615
                    z_real = in__b[in__o + istride * from0]
                    z_imag = 0.0
                    sum_real += w_real * z_real - w_imag * z_imag
                else:
                    from0 = factor * k1 * q + q + 2 * e2 * q - 1 & 18446744073709551615
                    z_real = in__b[in__o + istride * from0]
                    z_imag = in__b[in__o + istride * (from0 + 1)]
                    sum_real += 2.0 * (w_real * z_real - w_imag * z_imag)
                e2 += 1
            to0 = k1 * q + q + e1 * m - 1 & 18446744073709551615
            out_b[out_o + ostride * to0] = sum_real
    return

def gsl_fft_halfcomplex_radix2_backward(data, stride, n):
    status = gsl_fft_halfcomplex_radix2_transform(data, stride, n)
    return status

def gsl_fft_halfcomplex_radix2_inverse(data, stride, n):
    data_b, data_o = data or _N
    status = gsl_fft_halfcomplex_radix2_transform(data, stride, n)
    if status:
        return status
    norm = 1.0 / n if n else _fdiv(1.0, n)
    for i in range(n):
        data_b[data_o + stride * i] *= norm
    return status

def gsl_fft_halfcomplex_radix2_transform(data, stride, n):
    data_b, data_o = data or _N
    logn = 0
    if n == 1:
        return 0
    result = fft_binary_logn(n)
    if result == -1:
        gsl_error('n is not a power of 2', 4)
        return 4
    else:
        logn = result & 18446744073709551615
    p = n
    q = 1
    p_1 = n // 2
    for i in range(1, logn + 1):
        for b in range(q):
            z0 = data_b[data_o + stride * (b * p)]
            z1 = data_b[data_o + stride * (b * p + p_1)]
            t0_real = z0 + z1
            t1_real = z0 - z1
            data_b[data_o + stride * (b * p)] = t0_real
            data_b[data_o + stride * (b * p + p_1)] = t1_real
        w_real = 1.0
        w_imag = 0.0
        theta = 6.283185307179586 / p if p else _fdiv(6.283185307179586, p)
        s = _sin(theta)
        t = _sin(theta / 2.0)
        s2 = 2.0 * t * t
        for a in range(1, p_1 // 2):
            tmp_real = w_real - s * w_imag - s2 * w_real
            tmp_imag = w_imag + s * w_real - s2 * w_imag
            w_real = tmp_real
            w_imag = tmp_imag
            for b in range(q):
                z0_real = data_b[data_o + stride * (b * p + a)]
                z0_imag = data_b[data_o + stride * (b * p + p - a)]
                z1_real = data_b[data_o + stride * (b * p + p_1 - a)]
                z1_imag = -data_b[data_o + stride * (b * p + p_1 + a)]
                t0_real = z0_real + z1_real
                t0_imag = z0_imag + z1_imag
                t1_real = z0_real - z1_real
                t1_imag = z0_imag - z1_imag
                data_b[data_o + stride * (b * p + a)] = t0_real
                data_b[data_o + stride * (b * p + p_1 - a)] = t0_imag
                data_b[data_o + stride * (b * p + p_1 + a)] = w_real * t1_real - w_imag * t1_imag
                data_b[data_o + stride * (b * p + p - a)] = w_real * t1_imag + w_imag * t1_real
        if p_1 > 1:
            for b in range(q):
                data_b[data_o + stride * (b * p + p_1 // 2)] *= 2.0
                data_b[data_o + stride * (b * p + p_1 + p_1 // 2)] *= -2.0
        p_1 = p_1 // 2
        p = p // 2
        q = q * 2
    status = fft_real_bitreverse_order(data, stride, n, logn)
    return 0

def gsl_fft_halfcomplex_unpack(halfcomplex_coefficient, complex_coefficient, stride, n):
    halfcomplex_coefficient_b, halfcomplex_coefficient_o = halfcomplex_coefficient or _N
    complex_coefficient_b, complex_coefficient_o = complex_coefficient or _N
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return 1
    complex_coefficient_b[complex_coefficient_o + 2 * stride * 0] = halfcomplex_coefficient_b[halfcomplex_coefficient_o]
    complex_coefficient_b[complex_coefficient_o + (2 * stride * 0 + 1)] = 0.0
    i = 1
    while i < n - i & 18446744073709551615:
        hc_real = halfcomplex_coefficient_b[halfcomplex_coefficient_o + (2 * i - 1) * stride]
        hc_imag = halfcomplex_coefficient_b[halfcomplex_coefficient_o + 2 * i * stride]
        complex_coefficient_b[complex_coefficient_o + 2 * stride * i] = hc_real
        complex_coefficient_b[complex_coefficient_o + (2 * stride * i + 1)] = hc_imag
        complex_coefficient_b[complex_coefficient_o + 2 * stride * (n - i)] = hc_real
        complex_coefficient_b[complex_coefficient_o + (2 * stride * (n - i) + 1)] = -hc_imag
        i += 1
    if i == n - i & 18446744073709551615:
        complex_coefficient_b[complex_coefficient_o + 2 * stride * i] = halfcomplex_coefficient_b[halfcomplex_coefficient_o + (n - 1) * stride]
        complex_coefficient_b[complex_coefficient_o + (2 * stride * i + 1)] = 0.0
    return 0

def gsl_fft_halfcomplex_radix2_unpack(halfcomplex_coefficient, complex_coefficient, stride, n):
    halfcomplex_coefficient_b, halfcomplex_coefficient_o = halfcomplex_coefficient or _N
    complex_coefficient_b, complex_coefficient_o = complex_coefficient or _N
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return 1
    complex_coefficient_b[complex_coefficient_o + 2 * stride * 0] = halfcomplex_coefficient_b[halfcomplex_coefficient_o]
    complex_coefficient_b[complex_coefficient_o + (2 * stride * 0 + 1)] = 0.0
    i = 1
    while i < n - i & 18446744073709551615:
        hc_real = halfcomplex_coefficient_b[halfcomplex_coefficient_o + i * stride]
        hc_imag = halfcomplex_coefficient_b[halfcomplex_coefficient_o + (n - i) * stride]
        complex_coefficient_b[complex_coefficient_o + 2 * stride * i] = hc_real
        complex_coefficient_b[complex_coefficient_o + (2 * stride * i + 1)] = hc_imag
        complex_coefficient_b[complex_coefficient_o + 2 * stride * (n - i)] = hc_real
        complex_coefficient_b[complex_coefficient_o + (2 * stride * (n - i) + 1)] = -hc_imag
        i += 1
    if i == n - i & 18446744073709551615:
        complex_coefficient_b[complex_coefficient_o + 2 * stride * i] = halfcomplex_coefficient_b[halfcomplex_coefficient_o + i * stride]
        complex_coefficient_b[complex_coefficient_o + (2 * stride * i + 1)] = 0.0
    return 0

def gsl_fft_real_wavetable_alloc(n):
    n_factors = [0]
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return None
    wavetable = gsl_fft_real_wavetable()
    if wavetable is None:
        gsl_error('failed to allocate struct', 8)
        return None
    if n == 1:
        wavetable.trig = ([0.0, 0.0], 0)
    else:
        wavetable.trig = ([0.0] * (2 * (n // 2)), 0)
        if wavetable.trig is None:
            gsl_error('failed to allocate trigonometric lookup table', 8)
            return None
    wavetable.n = n
    status = fft_real_factorize(n, (n_factors, 0), (wavetable.factor, 0))
    if status:
        gsl_error('factorization failed', 6)
        return None
    wavetable.nf = n_factors[0]
    d_theta = _fdiv(6.283185307179586, float(n))
    t = 0
    product = 1
    for i in range(wavetable.nf):
        factor = wavetable.factor[i]
        wavetable.twiddle[i] = (wavetable.trig[0], wavetable.trig[1] + 2 * t)
        product_1 = product
        product *= factor
        q = n // product
        for j in range(1, factor):
            m = 0
            for k in range(1, (product_1 + 1) // 2):
                m = m + j * q
                m = m % n
                theta = d_theta * m
                wavetable.trig[0][wavetable.trig[1] + 2 * t] = _cos(theta)
                wavetable.trig[0][wavetable.trig[1] + 2 * t + 1] = _sin(theta)
                t += 1
    if t > n // 2:
        gsl_error('overflowed trigonometric lookup table', 7)
        return None
    return wavetable

def gsl_fft_real_workspace_alloc(n):
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return None
    workspace = gsl_fft_real_workspace()
    if workspace is None:
        gsl_error('failed to allocate struct', 8)
        return None
    workspace.n = n
    workspace.scratch = ([0.0] * n, 0)
    if workspace.scratch is None:
        gsl_error('failed to allocate scratch space', 8)
        return None
    return workspace

def gsl_fft_real_wavetable_free(wavetable):
    if not wavetable is not None:
        return
    wavetable.trig = ([0.0, 0.0], 0)

def gsl_fft_real_workspace_free(workspace):
    if not workspace is not None:
        return
    workspace.scratch = None

def gsl_fft_real_transform(data, stride, n, wavetable, work):
    data_b, data_o = data or _N
    nf = wavetable.nf
    product = 1
    scratch = work.scratch
    scratch_b, scratch_o = scratch or _N
    state = 0
    in_ = data
    istride = stride
    out = scratch
    ostride = 1
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return 1
    if n == 1:
        return 0
    if n != wavetable.n:
        gsl_error('wavetable does not match length of data', 4)
        return 4
    if n != work.n:
        gsl_error('workspace does not match length of data', 4)
        return 4
    for i in range(nf):
        factor = wavetable.factor[i]
        product_1 = product
        product *= factor
        q = n // product
        tskip = (product_1 + 1) // 2 - 1 & 18446744073709551615
        if state == 0:
            in_ = data
            istride = stride
            out = scratch
            ostride = 1
            state = 1
        else:
            in_ = scratch
            istride = 1
            out = data
            ostride = stride
            state = 0
        if factor == 2:
            twiddle1 = wavetable.twiddle[i]
            fft_real_pass_2(in_, istride, out, ostride, product, n, twiddle1)
        elif factor == 3:
            twiddle1 = wavetable.twiddle[i]
            twiddle2 = (twiddle1[0], twiddle1[1] + 2 * tskip)
            fft_real_pass_3(in_, istride, out, ostride, product, n, twiddle1, twiddle2)
        elif factor == 4:
            twiddle1 = wavetable.twiddle[i]
            twiddle2 = (twiddle1[0], twiddle1[1] + 2 * tskip)
            twiddle3 = (twiddle2[0], twiddle2[1] + 2 * tskip)
            fft_real_pass_4(in_, istride, out, ostride, product, n, twiddle1, twiddle2, twiddle3)
        elif factor == 5:
            twiddle1 = wavetable.twiddle[i]
            twiddle2 = (twiddle1[0], twiddle1[1] + 2 * tskip)
            twiddle3 = (twiddle2[0], twiddle2[1] + 2 * tskip)
            twiddle4 = (twiddle3[0], twiddle3[1] + 2 * tskip)
            fft_real_pass_5(in_, istride, out, ostride, product, n, twiddle1, twiddle2, twiddle3, twiddle4)
        else:
            twiddle1 = wavetable.twiddle[i]
            fft_real_pass_n(in_, istride, out, ostride, factor, product, n, twiddle1)
    if state == 1:
        for i in range(n):
            data_b[data_o + stride * i] = scratch_b[scratch_o + i]
    return 0

def fft_real_pass_2(in_, istride, out, ostride, product, n, twiddle):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle_b, twiddle_o = twiddle or _N
    factor = 2
    m = n // factor
    q = n // product
    product_1 = product // factor
    for k1 in range(q):
        from0 = k1 * product_1
        from1 = from0 + m
        r0 = in__b[in__o + istride * from0]
        r1 = in__b[in__o + istride * from1]
        s0 = r0 + r1
        s1 = r0 - r1
        to0 = product * k1
        to1 = to0 + product - 1 & 18446744073709551615
        out_b[out_o + ostride * to0] = s0
        out_b[out_o + ostride * to1] = s1
    if product_1 == 1:
        return
    for k in range(1, (product_1 + 1) // 2):
        w_real = twiddle_b[twiddle_o + 2 * (k - 1)]
        w_imag = -twiddle_b[twiddle_o + 2 * (k - 1) + 1]
        for k1 in range(q):
            from0 = k1 * product_1 + 2 * k - 1 & 18446744073709551615
            from1 = from0 + m
            f0_real = in__b[in__o + istride * from0]
            f0_imag = in__b[in__o + istride * (from0 + 1)]
            f1_real = in__b[in__o + istride * from1]
            f1_imag = in__b[in__o + istride * (from1 + 1)]
            z0_real = f0_real
            z0_imag = f0_imag
            z1_real = w_real * f1_real - w_imag * f1_imag
            z1_imag = w_real * f1_imag + w_imag * f1_real
            x0_real = z0_real + z1_real
            x0_imag = z0_imag + z1_imag
            x1_real = z0_real - z1_real
            x1_imag = z0_imag - z1_imag
            to0 = k1 * product + 2 * k - 1 & 18446744073709551615
            to1 = k1 * product + product - 2 * k - 1 & 18446744073709551615
            out_b[out_o + ostride * to0] = x0_real
            out_b[out_o + ostride * (to0 + 1)] = x0_imag
            out_b[out_o + ostride * to1] = x1_real
            out_b[out_o + ostride * (to1 + 1)] = -x1_imag
    if product_1 % 2 == 1:
        return
    for k1 in range(q):
        from0 = k1 * product_1 + product_1 - 1 & 18446744073709551615
        from1 = from0 + m
        to0 = k1 * product + product_1 - 1 & 18446744073709551615
        out_b[out_o + ostride * to0] = in__b[in__o + istride * from0]
        out_b[out_o + ostride * (to0 + 1)] = -in__b[in__o + istride * from1]
    return

def fft_real_pass_3(in_, istride, out, ostride, product, n, twiddle1, twiddle2):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle1_b, twiddle1_o = twiddle1 or _N
    twiddle2_b, twiddle2_o = twiddle2 or _N
    factor = 3
    m = n // factor
    q = n // product
    product_1 = product // factor
    tau = _sqrt(3.0) / 2.0
    for k1 in range(q):
        from0 = k1 * product_1
        from1 = from0 + m
        from2 = from1 + m
        z0_real = in__b[in__o + istride * from0]
        z1_real = in__b[in__o + istride * from1]
        z2_real = in__b[in__o + istride * from2]
        t1 = z1_real + z2_real
        x0_real = z0_real + t1
        x1_real = z0_real - t1 / 2.0
        x1_imag = -tau * (z1_real - z2_real)
        to0 = product * k1
        to1 = to0 + 2 * product_1 - 1 & 18446744073709551615
        out_b[out_o + ostride * to0] = x0_real
        out_b[out_o + ostride * to1] = x1_real
        out_b[out_o + ostride * (to1 + 1)] = x1_imag
    if product_1 == 1:
        return
    for k in range(1, (product_1 + 1) // 2):
        w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
        w1_imag = -twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
        w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
        w2_imag = -twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
        for k1 in range(q):
            from0 = k1 * product_1 + 2 * k - 1 & 18446744073709551615
            from1 = from0 + m
            from2 = from1 + m
            f0_real = in__b[in__o + istride * from0]
            f0_imag = in__b[in__o + istride * (from0 + 1)]
            f1_real = in__b[in__o + istride * from1]
            f1_imag = in__b[in__o + istride * (from1 + 1)]
            f2_real = in__b[in__o + istride * from2]
            f2_imag = in__b[in__o + istride * (from2 + 1)]
            z0_real = f0_real
            z0_imag = f0_imag
            z1_real = w1_real * f1_real - w1_imag * f1_imag
            z1_imag = w1_real * f1_imag + w1_imag * f1_real
            z2_real = w2_real * f2_real - w2_imag * f2_imag
            z2_imag = w2_real * f2_imag + w2_imag * f2_real
            t1_real = z1_real + z2_real
            t1_imag = z1_imag + z2_imag
            t2_real = z0_real - t1_real / 2.0
            t2_imag = z0_imag - t1_imag / 2.0
            t3_real = -tau * (z1_real - z2_real)
            t3_imag = -tau * (z1_imag - z2_imag)
            x0_real = z0_real + t1_real
            x0_imag = z0_imag + t1_imag
            x1_real = t2_real - t3_imag
            x1_imag = t2_imag + t3_real
            x2_real = t2_real + t3_imag
            x2_imag = t2_imag - t3_real
            to0 = k1 * product + 2 * k - 1 & 18446744073709551615
            to1 = to0 + 2 * product_1
            to2 = 2 * product_1 - 2 * k + k1 * product - 1 & 18446744073709551615
            out_b[out_o + ostride * to0] = x0_real
            out_b[out_o + ostride * (to0 + 1)] = x0_imag
            out_b[out_o + ostride * to1] = x1_real
            out_b[out_o + ostride * (to1 + 1)] = x1_imag
            out_b[out_o + ostride * to2] = x2_real
            out_b[out_o + ostride * (to2 + 1)] = -x2_imag
    if product_1 % 2 == 1:
        return
    for k1 in range(q):
        from0 = k1 * product_1 + product_1 - 1 & 18446744073709551615
        from1 = from0 + m
        from2 = from1 + m
        z0_real = in__b[in__o + istride * from0]
        z1_real = in__b[in__o + istride * from1]
        z2_real = in__b[in__o + istride * from2]
        t1 = z1_real - z2_real
        x0_real = z0_real + t1 / 2.0
        x0_imag = -tau * (z1_real + z2_real)
        x1_real = z0_real - t1
        to0 = k1 * product + product_1 - 1 & 18446744073709551615
        to1 = to0 + 2 * product_1
        out_b[out_o + ostride * to0] = x0_real
        out_b[out_o + ostride * (to0 + 1)] = x0_imag
        out_b[out_o + ostride * to1] = x1_real
    return

def fft_real_pass_4(in_, istride, out, ostride, product, n, twiddle1, twiddle2, twiddle3):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle1_b, twiddle1_o = twiddle1 or _N
    twiddle2_b, twiddle2_o = twiddle2 or _N
    twiddle3_b, twiddle3_o = twiddle3 or _N
    factor = 4
    m = n // factor
    q = n // product
    product_1 = product // factor
    for k1 in range(q):
        from0 = k1 * product_1
        from1 = from0 + m
        from2 = from1 + m
        from3 = from2 + m
        z0_real = in__b[in__o + istride * from0]
        z1_real = in__b[in__o + istride * from1]
        z2_real = in__b[in__o + istride * from2]
        z3_real = in__b[in__o + istride * from3]
        t1_real = z0_real + z2_real
        t2_real = z1_real + z3_real
        t3_real = z0_real - z2_real
        t4_real = -(z1_real - z3_real)
        x0_real = t1_real + t2_real
        x1_real = t3_real
        x1_imag = t4_real
        x2_real = t1_real - t2_real
        to0 = product * k1
        to1 = to0 + 2 * product_1 - 1 & 18446744073709551615
        to2 = to1 + 2 * product_1
        out_b[out_o + ostride * to0] = x0_real
        out_b[out_o + ostride * to1] = x1_real
        out_b[out_o + ostride * (to1 + 1)] = x1_imag
        out_b[out_o + ostride * to2] = x2_real
    if product_1 == 1:
        return
    for k in range(1, (product_1 + 1) // 2):
        w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
        w1_imag = -twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
        w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
        w2_imag = -twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
        w3_real = twiddle3_b[twiddle3_o + 2 * (k - 1)]
        w3_imag = -twiddle3_b[twiddle3_o + 2 * (k - 1) + 1]
        for k1 in range(q):
            from0 = k1 * product_1 + 2 * k - 1 & 18446744073709551615
            from1 = from0 + m
            from2 = from1 + m
            from3 = from2 + m
            f0_real = in__b[in__o + istride * from0]
            f0_imag = in__b[in__o + istride * (from0 + 1)]
            f1_real = in__b[in__o + istride * from1]
            f1_imag = in__b[in__o + istride * (from1 + 1)]
            f2_real = in__b[in__o + istride * from2]
            f2_imag = in__b[in__o + istride * (from2 + 1)]
            f3_real = in__b[in__o + istride * from3]
            f3_imag = in__b[in__o + istride * (from3 + 1)]
            z0_real = f0_real
            z0_imag = f0_imag
            z1_real = w1_real * f1_real - w1_imag * f1_imag
            z1_imag = w1_real * f1_imag + w1_imag * f1_real
            z2_real = w2_real * f2_real - w2_imag * f2_imag
            z2_imag = w2_real * f2_imag + w2_imag * f2_real
            z3_real = w3_real * f3_real - w3_imag * f3_imag
            z3_imag = w3_real * f3_imag + w3_imag * f3_real
            t1_real = z0_real + z2_real
            t1_imag = z0_imag + z2_imag
            t2_real = z1_real + z3_real
            t2_imag = z1_imag + z3_imag
            t3_real = z0_real - z2_real
            t3_imag = z0_imag - z2_imag
            t4_real = -(z1_real - z3_real)
            t4_imag = -(z1_imag - z3_imag)
            x0_real = t1_real + t2_real
            x0_imag = t1_imag + t2_imag
            x1_real = t3_real - t4_imag
            x1_imag = t3_imag + t4_real
            x2_real = t1_real - t2_real
            x2_imag = t1_imag - t2_imag
            x3_real = t3_real + t4_imag
            x3_imag = t3_imag - t4_real
            to0 = k1 * product + 2 * k - 1 & 18446744073709551615
            to1 = to0 + 2 * product_1
            to2 = 2 * product_1 - 2 * k + k1 * product - 1 & 18446744073709551615
            to3 = to2 + 2 * product_1
            out_b[out_o + ostride * to0] = x0_real
            out_b[out_o + ostride * (to0 + 1)] = x0_imag
            out_b[out_o + ostride * to1] = x1_real
            out_b[out_o + ostride * (to1 + 1)] = x1_imag
            out_b[out_o + ostride * to3] = x2_real
            out_b[out_o + ostride * (to3 + 1)] = -x2_imag
            out_b[out_o + ostride * to2] = x3_real
            out_b[out_o + ostride * (to2 + 1)] = -x3_imag
    else:
        k = max(1, (product_1 + 1) // 2)
    if product_1 % 2 == 1:
        return
    for k1 in range(q):
        from0 = k1 * product_1 + product_1 - 1 & 18446744073709551615
        from1 = from0 + m
        from2 = from1 + m
        from3 = from2 + m
        x0 = in__b[in__o + istride * from0]
        x1 = in__b[in__o + istride * from1]
        x2 = in__b[in__o + istride * from2]
        x3 = in__b[in__o + istride * from3]
        t1 = _fdiv(1.0, _sqrt(2.0)) * (x1 - x3)
        t2 = _fdiv(1.0, _sqrt(2.0)) * (x1 + x3)
        to0 = k1 * product + 2 * k - 1 & 18446744073709551615
        to1 = to0 + 2 * product_1
        out_b[out_o + ostride * to0] = x0 + t1
        out_b[out_o + ostride * (to0 + 1)] = -x2 - t2
        out_b[out_o + ostride * to1] = x0 - t1
        out_b[out_o + ostride * (to1 + 1)] = x2 - t2
    return

def fft_real_pass_5(in_, istride, out, ostride, product, n, twiddle1, twiddle2, twiddle3, twiddle4):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle1_b, twiddle1_o = twiddle1 or _N
    twiddle2_b, twiddle2_o = twiddle2 or _N
    twiddle3_b, twiddle3_o = twiddle3 or _N
    twiddle4_b, twiddle4_o = twiddle4 or _N
    factor = 5
    m = n // factor
    q = n // product
    product_1 = product // factor
    sina = _sin(1.2566370614359172)
    sinb = _sin(0.6283185307179586)
    for k1 in range(q):
        from0 = k1 * product_1
        from1 = from0 + m
        from2 = from1 + m
        from3 = from2 + m
        from4 = from3 + m
        z0_real = in__b[in__o + istride * from0]
        z1_real = in__b[in__o + istride * from1]
        z2_real = in__b[in__o + istride * from2]
        z3_real = in__b[in__o + istride * from3]
        z4_real = in__b[in__o + istride * from4]
        t1_real = z1_real + z4_real
        t2_real = z2_real + z3_real
        t3_real = z1_real - z4_real
        t4_real = z2_real - z3_real
        t5_real = t1_real + t2_real
        t6_real = _sqrt(5.0) / 4.0 * (t1_real - t2_real)
        t7_real = z0_real - t5_real / 4.0
        t8_real = t7_real + t6_real
        t9_real = t7_real - t6_real
        t10_real = -sina * t3_real - sinb * t4_real
        t11_real = -sinb * t3_real + sina * t4_real
        x0_real = z0_real + t5_real
        x1_real = t8_real
        x1_imag = t10_real
        x2_real = t9_real
        x2_imag = t11_real
        to0 = product * k1
        to1 = to0 + 2 * product_1 - 1 & 18446744073709551615
        to2 = to1 + 2 * product_1
        out_b[out_o + ostride * to0] = x0_real
        out_b[out_o + ostride * to1] = x1_real
        out_b[out_o + ostride * (to1 + 1)] = x1_imag
        out_b[out_o + ostride * to2] = x2_real
        out_b[out_o + ostride * (to2 + 1)] = x2_imag
    if product_1 == 1:
        return
    for k in range(1, (product_1 + 1) // 2):
        w1_real = twiddle1_b[twiddle1_o + 2 * (k - 1)]
        w1_imag = -twiddle1_b[twiddle1_o + 2 * (k - 1) + 1]
        w2_real = twiddle2_b[twiddle2_o + 2 * (k - 1)]
        w2_imag = -twiddle2_b[twiddle2_o + 2 * (k - 1) + 1]
        w3_real = twiddle3_b[twiddle3_o + 2 * (k - 1)]
        w3_imag = -twiddle3_b[twiddle3_o + 2 * (k - 1) + 1]
        w4_real = twiddle4_b[twiddle4_o + 2 * (k - 1)]
        w4_imag = -twiddle4_b[twiddle4_o + 2 * (k - 1) + 1]
        for k1 in range(q):
            from0 = k1 * product_1 + 2 * k - 1 & 18446744073709551615
            from1 = from0 + m
            from2 = from1 + m
            from3 = from2 + m
            from4 = from3 + m
            f0_real = in__b[in__o + istride * from0]
            f0_imag = in__b[in__o + istride * (from0 + 1)]
            f1_real = in__b[in__o + istride * from1]
            f1_imag = in__b[in__o + istride * (from1 + 1)]
            f2_real = in__b[in__o + istride * from2]
            f2_imag = in__b[in__o + istride * (from2 + 1)]
            f3_real = in__b[in__o + istride * from3]
            f3_imag = in__b[in__o + istride * (from3 + 1)]
            f4_real = in__b[in__o + istride * from4]
            f4_imag = in__b[in__o + istride * (from4 + 1)]
            z0_real = f0_real
            z0_imag = f0_imag
            z1_real = w1_real * f1_real - w1_imag * f1_imag
            z1_imag = w1_real * f1_imag + w1_imag * f1_real
            z2_real = w2_real * f2_real - w2_imag * f2_imag
            z2_imag = w2_real * f2_imag + w2_imag * f2_real
            z3_real = w3_real * f3_real - w3_imag * f3_imag
            z3_imag = w3_real * f3_imag + w3_imag * f3_real
            z4_real = w4_real * f4_real - w4_imag * f4_imag
            z4_imag = w4_real * f4_imag + w4_imag * f4_real
            t1_real = z1_real + z4_real
            t1_imag = z1_imag + z4_imag
            t2_real = z2_real + z3_real
            t2_imag = z2_imag + z3_imag
            t3_real = z1_real - z4_real
            t3_imag = z1_imag - z4_imag
            t4_real = z2_real - z3_real
            t4_imag = z2_imag - z3_imag
            t5_real = t1_real + t2_real
            t5_imag = t1_imag + t2_imag
            t6_real = _sqrt(5.0) / 4.0 * (t1_real - t2_real)
            t6_imag = _sqrt(5.0) / 4.0 * (t1_imag - t2_imag)
            t7_real = z0_real - t5_real / 4.0
            t7_imag = z0_imag - t5_imag / 4.0
            t8_real = t7_real + t6_real
            t8_imag = t7_imag + t6_imag
            t9_real = t7_real - t6_real
            t9_imag = t7_imag - t6_imag
            t10_real = -sina * t3_real - sinb * t4_real
            t10_imag = -sina * t3_imag - sinb * t4_imag
            t11_real = -sinb * t3_real + sina * t4_real
            t11_imag = -sinb * t3_imag + sina * t4_imag
            x0_real = z0_real + t5_real
            x0_imag = z0_imag + t5_imag
            x1_real = t8_real - t10_imag
            x1_imag = t8_imag + t10_real
            x2_real = t9_real - t11_imag
            x2_imag = t9_imag + t11_real
            x3_real = t9_real + t11_imag
            x3_imag = t9_imag - t11_real
            x4_real = t8_real + t10_imag
            x4_imag = t8_imag - t10_real
            to0 = k1 * product + 2 * k - 1 & 18446744073709551615
            to1 = to0 + 2 * product_1
            to2 = to1 + 2 * product_1
            to3 = 2 * product_1 - 2 * k + k1 * product - 1 & 18446744073709551615
            to4 = to3 + 2 * product_1
            out_b[out_o + ostride * to0] = x0_real
            out_b[out_o + ostride * (to0 + 1)] = x0_imag
            out_b[out_o + ostride * to1] = x1_real
            out_b[out_o + ostride * (to1 + 1)] = x1_imag
            out_b[out_o + ostride * to2] = x2_real
            out_b[out_o + ostride * (to2 + 1)] = x2_imag
            out_b[out_o + ostride * to3] = x4_real
            out_b[out_o + ostride * (to3 + 1)] = -x4_imag
            out_b[out_o + ostride * to4] = x3_real
            out_b[out_o + ostride * (to4 + 1)] = -x3_imag
    if product_1 % 2 == 1:
        return
    for k1 in range(q):
        from0 = k1 * product_1 + product_1 - 1 & 18446744073709551615
        from1 = from0 + m
        from2 = from1 + m
        from3 = from2 + m
        from4 = from3 + m
        z0_real = in__b[in__o + istride * from0]
        z1_real = in__b[in__o + istride * from1]
        z2_real = in__b[in__o + istride * from2]
        z3_real = in__b[in__o + istride * from3]
        z4_real = in__b[in__o + istride * from4]
        t1 = z1_real - z4_real
        t2 = z1_real + z4_real
        t3 = z2_real - z3_real
        t4 = z2_real + z3_real
        t5 = t1 - t3
        t6 = z0_real + t5 / 4.0
        t7 = _sqrt(5.0) / 4.0 * (t1 + t3)
        to0 = k1 * product + product_1 - 1 & 18446744073709551615
        to1 = to0 + 2 * product_1
        to2 = to1 + 2 * product_1
        out_b[out_o + ostride * to0] = t6 + t7
        out_b[out_o + ostride * (to0 + 1)] = -sinb * t2 - sina * t4
        out_b[out_o + ostride * to1] = t6 - t7
        out_b[out_o + ostride * (to1 + 1)] = -sina * t2 + sinb * t4
        out_b[out_o + ostride * to2] = z0_real - t5
    return

def fft_real_pass_n(in_, istride, out, ostride, factor, product, n, twiddle):
    in__b, in__o = in_ or _N
    out_b, out_o = out or _N
    twiddle_b, twiddle_o = twiddle or _N
    m = n // factor
    q = n // product
    product_1 = product // factor
    d_theta = _fdiv(6.283185307179586, float(factor))
    cos_d_theta = _cos(d_theta)
    sin_d_theta = _sin(d_theta)
    for k1 in range(q):
        dw_real = 1.0
        dw_imag = 0.0
        e1 = 0
        while e1 <= factor - e1 & 18446744073709551615:
            sum_real = 0.0
            sum_imag = 0.0
            w_real = 1.0
            w_imag = 0.0
            if e1 > 0:
                tmp_real = dw_real * cos_d_theta + dw_imag * sin_d_theta
                tmp_imag = -dw_real * sin_d_theta + dw_imag * cos_d_theta
                dw_real = tmp_real
                dw_imag = tmp_imag
            for e2 in range(factor):
                z_real = in__b[in__o + istride * (k1 * product_1 + e2 * m)]
                if e2 > 0:
                    tmp_real = dw_real * w_real - dw_imag * w_imag
                    tmp_imag = dw_real * w_imag + dw_imag * w_real
                    w_real = tmp_real
                    w_imag = tmp_imag
                sum_real += w_real * z_real
                sum_imag += w_imag * z_real
            if e1 == 0:
                to0 = product * k1
                out_b[out_o + ostride * to0] = sum_real
            elif e1 < factor - e1 & 18446744073709551615:
                to0 = k1 * product + 2 * e1 * product_1 - 1 & 18446744073709551615
                out_b[out_o + ostride * to0] = sum_real
                out_b[out_o + ostride * (to0 + 1)] = sum_imag
            elif e1 == factor - e1 & 18446744073709551615:
                to0 = k1 * product + 2 * e1 * product_1 - 1 & 18446744073709551615
                out_b[out_o + ostride * to0] = sum_real
            e1 += 1
    if product_1 == 1:
        return
    for k in range(1, (product_1 + 1) // 2):
        for k1 in range(q):
            dw_real = 1.0
            dw_imag = 0.0
            for e1 in range(factor):
                sum_real = 0.0
                sum_imag = 0.0
                w_real = 1.0
                w_imag = 0.0
                if e1 > 0:
                    tmp_real = dw_real * cos_d_theta + dw_imag * sin_d_theta
                    tmp_imag = -dw_real * sin_d_theta + dw_imag * cos_d_theta
                    dw_real = tmp_real
                    dw_imag = tmp_imag
                for e2 in range(factor):
                    tskip = _i32((product_1 + 1) // 2 - 1)
                    from0 = k1 * product_1 + 2 * k + e2 * m - 1 & 18446744073709551615
                    if e2 == 0:
                        tw_real = 1.0
                        tw_imag = 0.0
                    else:
                        t_index = k - 1 + (e2 - 1) * tskip & 18446744073709551615
                        tw_real = twiddle_b[twiddle_o + 2 * t_index]
                        tw_imag = -twiddle_b[twiddle_o + 2 * t_index + 1]
                    f0_real = in__b[in__o + istride * from0]
                    f0_imag = in__b[in__o + istride * (from0 + 1)]
                    z_real = tw_real * f0_real - tw_imag * f0_imag
                    z_imag = tw_real * f0_imag + tw_imag * f0_real
                    if e2 > 0:
                        tmp_real = dw_real * w_real - dw_imag * w_imag
                        tmp_imag = dw_real * w_imag + dw_imag * w_real
                        w_real = tmp_real
                        w_imag = tmp_imag
                    sum_real += w_real * z_real - w_imag * z_imag
                    sum_imag += w_real * z_imag + w_imag * z_real
                if e1 < factor - e1 & 18446744073709551615:
                    to0 = k1 * product - 1 + 2 * e1 * product_1 + 2 * k & 18446744073709551615
                    out_b[out_o + ostride * to0] = sum_real
                    out_b[out_o + ostride * (to0 + 1)] = sum_imag
                else:
                    to0 = k1 * product - 1 + 2 * (factor - e1) * product_1 - 2 * k & 18446744073709551615
                    out_b[out_o + ostride * to0] = sum_real
                    out_b[out_o + ostride * (to0 + 1)] = -sum_imag
    else:
        k = max(1, (product_1 + 1) // 2)
    if product_1 % 2 == 1:
        return
    tw_arg = _fdiv(3.141592653589793, float(factor))
    cos_tw_arg = _cos(tw_arg)
    sin_tw_arg = -_sin(tw_arg)
    for k1 in range(q):
        dw_real = 1.0
        dw_imag = 0.0
        for e1 in range(factor):
            sum_real = 0.0
            sum_imag = 0.0
            w_real = 1.0
            w_imag = 0.0
            tw_real = 1.0
            tw_imag = 0.0
            if e1 > 0:
                t_real = dw_real * cos_d_theta + dw_imag * sin_d_theta
                t_imag = -dw_real * sin_d_theta + dw_imag * cos_d_theta
                dw_real = t_real
                dw_imag = t_imag
            for e2 in range(factor):
                if e2 > 0:
                    tmp_real = tw_real * cos_tw_arg - tw_imag * sin_tw_arg
                    tmp_imag = tw_real * sin_tw_arg + tw_imag * cos_tw_arg
                    tw_real = tmp_real
                    tw_imag = tmp_imag
                if e2 > 0:
                    tmp_real = dw_real * w_real - dw_imag * w_imag
                    tmp_imag = dw_real * w_imag + dw_imag * w_real
                    w_real = tmp_real
                    w_imag = tmp_imag
                from0 = k1 * product_1 + 2 * k + e2 * m - 1 & 18446744073709551615
                f0_real = in__b[in__o + istride * from0]
                z_real = tw_real * f0_real
                z_imag = tw_imag * f0_real
                sum_real += w_real * z_real - w_imag * z_imag
                sum_imag += w_real * z_imag + w_imag * z_real
            if e1 + 1 < factor - e1 & 18446744073709551615:
                to0 = k1 * product - 1 + 2 * e1 * product_1 + 2 * k & 18446744073709551615
                out_b[out_o + ostride * to0] = sum_real
                out_b[out_o + ostride * (to0 + 1)] = sum_imag
            elif e1 + 1 == factor - e1 & 18446744073709551615:
                to0 = k1 * product - 1 + 2 * e1 * product_1 + 2 * k & 18446744073709551615
                out_b[out_o + ostride * to0] = sum_real
            else:
                to0 = k1 * product - 1 + 2 * (factor - e1) * product_1 - 2 * k & 18446744073709551615
                out_b[out_o + ostride * to0] = sum_real
                out_b[out_o + ostride * (to0 + 1)] = -sum_imag
    return

def gsl_fft_real_radix2_transform(data, stride, n):
    data_b, data_o = data or _N
    logn = 0
    if n == 1:
        return 0
    result = fft_binary_logn(n)
    if result == -1:
        gsl_error('n is not a power of 2', 4)
        return 4
    else:
        logn = result & 18446744073709551615
    status = fft_real_bitreverse_order(data, stride, n, logn)
    p = 1
    q = n
    for i in range(1, logn + 1):
        p_1 = p
        p = 2 * p
        q = q // 2
        for b in range(q):
            t0_real = data_b[data_o + stride * (b * p)] + data_b[data_o + stride * (b * p + p_1)]
            t1_real = data_b[data_o + stride * (b * p)] - data_b[data_o + stride * (b * p + p_1)]
            data_b[data_o + stride * (b * p)] = t0_real
            data_b[data_o + stride * (b * p + p_1)] = t1_real
        w_real = 1.0
        w_imag = 0.0
        theta = -6.283185307179586 / p if p else _fdiv(-6.283185307179586, p)
        s = _sin(theta)
        t = _sin(theta / 2.0)
        s2 = 2.0 * t * t
        for a in range(1, p_1 // 2):
            tmp_real = w_real - s * w_imag - s2 * w_real
            tmp_imag = w_imag + s * w_real - s2 * w_imag
            w_real = tmp_real
            w_imag = tmp_imag
            for b in range(q):
                z0_real = data_b[data_o + stride * (b * p + a)]
                z0_imag = data_b[data_o + stride * (b * p + p_1 - a)]
                z1_real = data_b[data_o + stride * (b * p + p_1 + a)]
                z1_imag = data_b[data_o + stride * (b * p + p - a)]
                t0_real = z0_real + w_real * z1_real - w_imag * z1_imag
                t0_imag = z0_imag + w_real * z1_imag + w_imag * z1_real
                t1_real = z0_real - w_real * z1_real + w_imag * z1_imag
                t1_imag = z0_imag - w_real * z1_imag - w_imag * z1_real
                data_b[data_o + stride * (b * p + a)] = t0_real
                data_b[data_o + stride * (b * p + p - a)] = t0_imag
                data_b[data_o + stride * (b * p + p_1 - a)] = t1_real
                data_b[data_o + stride * (b * p + p_1 + a)] = -t1_imag
        if p_1 > 1:
            for b in range(q):
                data_b[data_o + stride * (b * p + p - p_1 // 2)] *= -1.0
    return 0

def gsl_fft_real_unpack(real_coefficient, complex_coefficient, stride, n):
    real_coefficient_b, real_coefficient_o = real_coefficient or _N
    complex_coefficient_b, complex_coefficient_o = complex_coefficient or _N
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return 1
    for i in range(n):
        complex_coefficient_b[complex_coefficient_o + 2 * stride * i] = real_coefficient_b[real_coefficient_o + i * stride]
        complex_coefficient_b[complex_coefficient_o + (2 * stride * i + 1)] = 0.0
    return 0
from .._err import gsl_error

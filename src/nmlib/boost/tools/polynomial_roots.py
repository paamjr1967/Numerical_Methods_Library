"""polynomial_roots

Copyright Nick Thompson 2026.

Translated from boost/math/tools/polynomial_roots.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _copysign, _isfinite

def log2_abs(x):
    return _inf if x == 0.0 else -_log2(abs(x))
class hull_point():
    def __init__(self):
        self.index = 0
        self.height = 0.0
def slope_2(a, b):
    return _div(b.height - a.height, float((b.index - a.index) & 0xffffffffffffffff))
def lower_newton_hull(a):
    hull = []
    for j in range(len(a)):
        if a[j] == 0.0:
            continue
        p = _agg(hull_point(), ('index', 'height'), (j, log2_abs(a[j]),))
        while len(hull) >= 2 and slope_2(hull[len(hull) - 2], hull[-1]) >= slope_2(hull[-1], p):
            hull.pop()
        hull.append(_cp(p))
    return hull
def hull_heights(hull, degree):
    heights = [0.0]*(degree + 1)
    edge = 0
    for j in range(0, degree + 1):
        while edge + 1 < len(hull) and j > hull[edge + 1].index:
            edge += 1
        if j == hull[edge].index or edge + 1 == len(hull):
            heights[j] = hull[edge].height
        else:
            t = _div(float((j - hull[edge].index) & 0xffffffffffffffff), float((hull[edge + 1].index - hull[edge].index) & 0xffffffffffffffff))
            heights[j] = hull[edge].height + t * (hull[edge + 1].height - hull[edge].height)
    return heights
class radial_piece():
    def __init__(self):
        self.log2_inner = 0.0
        self.log2_outer = 0.0
        self.lower = 0
        self.upper = 0
def make_radial_pieces(a, precision):
    d = (len(a) - 1) & 0xffffffffffffffff
    if d == 1:
        return [_agg(radial_piece(), ('log2_inner', 'log2_outer', 'lower', 'upper'), (-_inf, _inf, 0, 1,))]
    hull = lower_newton_hull(a)
    heights = hull_heights(hull, d)
    m = float(precision)
    lower_slope = [0.0]*(d + 1)
    upper_slope = [0.0]*(d + 1)
    upper_slope[0] = -_inf
    lower_slope[d] = _inf
    for j in range(0, d + 1):
        shifted = heights[j] - m
        if j != 0:
            high = -_inf
            for p in hull:
                if p.index < j:
                    high = max(high, _div(shifted - p.height, float((j - p.index) & 0xffffffffffffffff)))
            upper_slope[j] = high
        if j != d:
            low = _inf
            for p2 in hull:
                if p2.index > j:
                    low = min(low, _div(p2.height - shifted, float((p2.index - j) & 0xffffffffffffffff)))
            lower_slope[j] = low
    log_a0 = _log2(abs(a[0]))
    log_ad = _log2(abs(a[d]))
    start = _inf
    finish = -_inf
    for i in range(1, d + 1):
        if a[i] != 0.0:
            start = min(start, _div(log_a0 - _log2(abs(a[i])), float(i)))
        if a[d - i] != 0.0:
            finish = max(finish, _div(_log2(abs(a[d - i])) - log_ad, float(i)))
    start -= 1.0
    finish += 1.0
    pieces = []
    first_upper = 1
    while first_upper <= d and start > upper_slope[first_upper]:
        first_upper += 1
    first_upper = min(first_upper, d)
    pieces.append(_agg(radial_piece(), ('log2_inner', 'log2_outer', 'lower', 'upper'), (-_inf, start, 0, first_upper,)))
    s = start
    previous_lower = 0
    previous_upper = first_upper
    guard = 0
    while s < finish and (guard, guard := guard + 1)[0] < 66 * d + 16:
        l = previous_lower
        while l < d and not (lower_slope[l] > s):
            l += 1
        u = max(l, previous_upper)
        while u < d and upper_slope[u] - s < _div(m, float((((u - l) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff)):
            u += 1
        next_ = s + _div(m, float((((u - l) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff))
        if not (next_ > s):
            next_ = float_next_2(s)
        pieces.append(_agg(radial_piece(), ('log2_inner', 'log2_outer', 'lower', 'upper'), (s, next_, l, u,)))
        previous_lower = l
        previous_upper = u
        s = next_
    last_lower = previous_lower
    while last_lower < d and not (lower_slope[last_lower] > s):
        last_lower += 1
    pieces.append(_agg(radial_piece(), ('log2_inner', 'log2_outer', 'lower', 'upper'), (s, _inf, last_lower, d,)))
    return pieces
def newton_correction(a, z):
    n = (len(a) - 1) & 0xffffffffffffffff
    if abs(z) <= 1.0:
        f = complex(a[n])
        df = complex(0.0)
        i = n
        while (i, i := (i - 1) & 0xffffffffffffffff)[0] > 0:
            df = df * z + f
            f = f * z + complex(a[i])
        if f == complex(0.0):
            return f
        return complex(0.0) if df == complex(0.0) else _cdiv(f, df)
    w = _cdiv(1.0, z)
    q = complex(a[0])
    dq = complex(0.0)
    for i2 in range(1, n + 1):
        dq = dq * w + q
        q = q * w + complex(a[i2])
    if q == complex(0.0):
        return q
    denominator = float(n) - _cdiv(w * dq, q)
    return complex(0.0) if denominator == complex(0.0) else _cdiv(z, denominator)
def newton_correction_2(a, z):
    n = (len(a) - 1) & 0xffffffffffffffff
    if abs(z) <= 1.0:
        f = a[n]
        df = complex(0.0)
        i = n
        while (i, i := (i - 1) & 0xffffffffffffffff)[0] > 0:
            df = df * z + f
            f = f * z + a[i]
        if f == complex(0.0):
            return f
        return complex(0.0) if df == complex(0.0) else _cdiv(f, df)
    w = _cdiv(1.0, z)
    q = a[0]
    dq = complex(0.0)
    for i2 in range(1, n + 1):
        dq = dq * w + q
        q = q * w + a[i2]
    if q == complex(0.0):
        return q
    denominator = float(n) - _cdiv(w * dq, q)
    return complex(0.0) if denominator == complex(0.0) else _cdiv(z, denominator)
def scaled_residual(a, z):
    n = (len(a) - 1) & 0xffffffffffffffff
    reversed = abs(z) > 1.0
    x = _cdiv(1.0, z) if reversed else z
    ax = abs(x)
    f = complex(a[0] if reversed else a[n])
    scale = abs(f)
    for i in range(1, n + 1):
        c = a[i] if reversed else a[n - i]
        f = f * x + c
        scale = scale * ax + abs(c)
    return _div(abs(f), max(scale, 2.2250738585072014e-308))
def scaled_residual_2(a, z):
    n = (len(a) - 1) & 0xffffffffffffffff
    reversed = abs(z) > 1.0
    x = _cdiv(1.0, z) if reversed else z
    ax = abs(x)
    f = a[0] if reversed else a[n]
    scale = abs(f)
    for i in range(1, n + 1):
        c = a[i] if reversed else a[n - i]
        f = f * x + c
        scale = scale * ax + abs(c)
    return _div(abs(f), max(scale, 2.2250738585072014e-308))
def aberth(a, interest):
    while len(a) > 1 and abs(a[-1]) == 0.0:
        a.pop()
    n = (len(a) - 1) & 0xffffffffffffffff
    if n == 0:
        return []
    if n == 1:
        return [_cdiv(-a[0], a[1])]
    leading = a[-1]
    log_leading = _log(abs(leading))
    log_radius = -_inf
    for i in range(n):
        if a[i] != complex(0.0):
            log_radius = max(log_radius, _div(_log(abs(a[i])) - log_leading, float((n - i) & 0xffffffffffffffff)))
    radius = 2.0 * _exp(log_radius)
    if not (radius > 0.0) or not _isfinite(radius):
        radius = 1.0
    pi = 3.141592653589793
    roots = [0j]*n
    polygon = []
    for i2 in range(0, n + 1):
        if a[i2] != complex(0.0):
            p = _agg(hull_point(), ('index', 'height'), (i2, -_log2(abs(a[i2])),))
            while len(polygon) >= 2 and slope_2(polygon[len(polygon) - 2], polygon[-1]) >= slope_2(polygon[-1], p):
                polygon.pop()
            polygon.append(_cp(p))
    root_index = 0
    for edge in range(1, len(polygon)):
        count = (polygon[edge].index - polygon[edge - 1].index) & 0xffffffffffffffff
        edge_radius = _exp2(slope_2(polygon[edge - 1], polygon[edge]))
        if not (edge_radius > 0.0) or not _isfinite(edge_radius):
            edge_radius = radius
        k = 0
        while k < count:
            scramble = _fmod(float(root_index + 1) * 0.6180339887498949, 1.0)
            angle = _div(2.0 * pi * (float(k) + 0.25 + _div(float(edge), float(len(polygon))) + 0.2 * scramble), float(count))
            radial_jitter = 0.95 + 0.1 * scramble
            roots[root_index] = radial_jitter * edge_radius * complex(_cos(angle), _sin(angle))
            k += 1
            root_index += 1
    eps = 2.220446049250313e-16
    global_ = not _isfinite(interest)
    acceptable = 16.0 * float(n) * eps
    last_acceptable = [0j]*(n if global_ else 0)
    has_acceptable = [0]*(n if global_ else 0)
    active = [1]*n
    remaining = n
    max_iterations = 20 + _u32(_log2(float(n)))
    if not _isfinite(interest):
        max_iterations = 400 + _u32(_log2(float(n)))
    iteration = 0
    while iteration < max_iterations and remaining != 0:
        for i3 in range(n):
            if not (active[i3] != 0):
                continue
            newton = newton_correction_2(a, roots[i3])
            repulsion_re = 0.0
            repulsion_im = 0.0
            xi = roots[i3].real
            yi = roots[i3].imag
            for j in range(n):
                dx = xi - roots[j].real
                dy = yi - roots[j].imag
                norm = dx * dx + dy * dy
                if j != i3 and norm > 0.0:
                    repulsion_re += _div(dx, norm)
                    repulsion_im -= _div(dy, norm)
            repulsion = complex(repulsion_re, repulsion_im)
            denominator = 1.0 - newton * repulsion
            correction = newton if denominator == complex(0.0) else _cdiv(newton, denominator)
            if not _isfinite(correction.real) or not _isfinite(correction.imag):
                correction = newton
            if not _isfinite(correction.real) or not _isfinite(correction.imag):
                continue
            roots[i3] = roots[i3] - correction
            converged = abs(correction) <= 4.0 * eps * abs(roots[i3])
            if global_:
                acceptable_now = scaled_residual_2(a, roots[i3]) <= acceptable
                if acceptable_now:
                    last_acceptable[i3] = roots[i3]
                    has_acceptable[i3] = 1
                converged = converged and acceptable_now
            if converged or (iteration >= 2 and abs(roots[i3]) > 2.0 * interest):
                active[i3] = 0
                remaining = (remaining - 1) & 0xffffffffffffffff
        if iteration >= 2 and _isfinite(interest):
            wanted_moving = False
            i4 = 0
            while i4 < n and not wanted_moving:
                wanted_moving = active[i4] != 0 and abs(roots[i4]) <= 1.25 * interest
                i4 += 1
            if not wanted_moving:
                break
        iteration += 1
    if global_:
        for i5 in range(n):
            if has_acceptable[i5] != 0 and not (scaled_residual_2(a, roots[i5]) <= acceptable):
                roots[i5] = last_acceptable[i5]
    return roots
def root_of_unity(k, n):
    angle = _div(6.283185307179586 * float(k), float(n))
    return complex(_cos(angle), _sin(angle))
def inclusion_radius(a, z):
    n = (len(a) - 1) & 0xffffffffffffffff
    eps = 2.220446049250313e-16
    reversed = abs(z) > 1.0
    x = _cdiv(1.0, z) if reversed else z
    ax = abs(x)
    f = complex(a[0] if reversed else a[n])
    df = complex(0.0)
    scale = abs(f)
    for i in range(1, n + 1):
        c = a[i] if reversed else a[n - i]
        df = df * x + f
        f = f * x + c
        scale = scale * ax + abs(c)
    derivative = abs(float(n) * f - x * df) if reversed else abs(df)
    numerator = max(abs(f), eps * scale) * (abs(z) if reversed else 1.0)
    if not (derivative > 0.0):
        return _inf
    return _div(float(n) * numerator, derivative)
def piecewise(coefficients):
    precision = 53
    while not (not coefficients) and coefficients[-1] == 0.0:
        coefficients.pop()
    if not coefficients:
        raise _domain_error('polynomial_roots: the zero polynomial has no finite root set')
    for coefficient in coefficients:
        if not _isfinite(coefficient):
            raise _domain_error('polynomial_roots: coefficients must be finite')
    if len(coefficients) == 1:
        return []
    zero_roots = 0
    while zero_roots + 1 < len(coefficients) and coefficients[zero_roots] == 0.0:
        zero_roots += 1
    if zero_roots != 0:
        _erase(coefficients, (coefficients, 0), _padd((coefficients, 0), _s64(zero_roots)))
    degree = (len(coefficients) - 1) & 0xffffffffffffffff
    pieces = make_radial_pieces(coefficients, 53)
    candidates = []
    taylor_degree = min(degree, 212)
    log_min = _log2(2.2250738585072014e-308)
    log_max = _log2(1.7976931348623157e+308)
    for piece in pieces:
        if (piece.upper <= piece.lower or not _isfinite(piece.log2_inner)) or not _isfinite(piece.log2_outer):
            continue
        inner = _exp2(piece.log2_inner)
        outer = _exp2(piece.log2_outer)
        gamma = (inner + outer)/2.0
        rho = 0.75 * (outer - inner)
        if (not (gamma > 0.0) or not (rho > 0.0)) or not _isfinite(gamma + rho):
            continue
        delta = (piece.upper - piece.lower) & 0xffffffffffffffff
        sectors = _u64(_ceil(_div(6.283185307179586 * gamma, rho)))
        sectors = max(1, sectors)
        local_degree = min(delta, taylor_degree)
        log_gamma = _log2(gamma)
        common_log = -_inf
        j = piece.lower
        while j <= piece.upper:
            if coefficients[j] != 0.0:
                common_log = max(common_log, _log2(abs(coefficients[j])) + float(j) * log_gamma)
            j += 1
        local = [[0j]*(local_degree + 1) for _ in range(sectors)]
        residues = [[0j]*sectors for _ in range((local_degree + 1))]
        exponent = piece.lower
        while exponent <= piece.upper:
            if coefficients[exponent] == 0.0:
                exponent += 1
                continue
            log_term = _log2(abs(coefficients[exponent])) + float(exponent) * log_gamma - common_log
            if log_term < log_min:
                exponent += 1
                continue
            term = _copysign(_exp2(min(log_term, log_max)), coefficients[exponent])
            limit = min(exponent, local_degree)
            for derivative in range(0, limit + 1):
                residues[derivative][exponent % sectors] = residues[derivative][exponent % sectors] + term
                if derivative != limit:
                    term *= _div(float((exponent - derivative) & 0xffffffffffffffff), float(derivative + 1)) * _div(rho, gamma)
            exponent += 1
        dft = fft().init(sectors)
        for derivative2 in range(0, local_degree + 1):
            values = residues[derivative2]
            _t1 = values
            for _t2 in range(len(_t1)):
                v = (_t1, _t2)
                v[0][v[1]] = _conj(v[0][v[1]])
            dft.transform(values)
            for k in range(sectors):
                local[k][derivative2] = _conj(values[k])
        for k2 in range(sectors):
            coefficient_norm = 0.0
            for coefficient2 in local[k2]:
                coefficient_norm += abs(coefficient2)
            discarded = 0.0
            effective_size = len(local[k2])
            discard_limit = 1.7763568394002505e-15 * coefficient_norm
            while effective_size > 1 and discarded + abs(local[k2][effective_size - 1]) <= discard_limit:
                discarded += abs(local[k2][effective_size - 1])
                effective_size = (effective_size - 1) & 0xffffffffffffffff
            _resize(local[k2], effective_size, lambda: 0j)
            local_roots = aberth(_cp(local[k2]), 1.05)
            phase = root_of_unity(k2, sectors)
            for t in local_roots:
                if abs(t) > 1.05:
                    continue
                local_value = local[k2][-1]
                local_derivative = complex(0.0)
                local_scale = abs(local[k2][-1])
                q = (len(local[k2]) - 1) & 0xffffffffffffffff
                while (q, q := (q - 1) & 0xffffffffffffffff)[0] > 0:
                    local_derivative = local_derivative * t + local_value
                    local_value = local_value * t + local[k2][q]
                    local_scale = local_scale * abs(t) + abs(local[k2][q])
                local_scale = max(local_scale, 2.2250738585072014e-308)
                if (not _isfinite(local_value.real) or not _isfinite(local_value.imag)) or abs(local_value) > _sqrt(2.220446049250313e-16) * local_scale:
                    continue
                z = phase * (gamma + rho * t)
                modulus = abs(z)
                if modulus >= inner * 0.9999999999999929 and modulus <= outer * 1.000000000000007:
                    error = abs(local_value) + 1.7763568394002505e-15 * local_scale
                    radius = _div(4.0 * error, abs(local_derivative)) * rho if abs(local_derivative) > 0.0 else _inf
                    candidates.append(_agg(candidate(), ('z', 'radius', 'residual'), (z, radius, _div(abs(local_value), local_scale),)))
    eps = 2.220446049250313e-16
    by_real = (lambda a, b: a.real < b.real or (a.real == b.real and a.imag < b.imag))
    _erase(candidates, _remove_if((candidates, 0), (candidates, len(candidates)), (lambda c: (not _isfinite(c.z.real) or not _isfinite(c.z.imag)) or not (c.radius < _inf))), (candidates, len(candidates)))
    _sort((candidates, 0), (candidates, len(candidates)), (lambda a, b: by_real(a.z, b.z)))
    representatives = []
    kept = []
    for c in candidates:
        copy = False
        k3 = len(kept)
        while (k3, k3 := (k3 - 1) & 0xffffffffffffffff)[0] > 0 and c.z.real - (kept[k3].z).real <= c.radius:
            if abs(c.z - kept[k3].z) <= min(c.radius, kept[k3].radius):
                if c.residual < kept[k3].residual:
                    kept[k3] = _cp(c)
                copy = True
                break
        if not copy:
            kept.append(_cp(c))
    for c2 in kept:
        representatives.append(c2.z)
    polished = representatives
    def f1(z2):
        previous = _inf
        for i in range(64):
            step = newton_correction(coefficients, z2[0][z2[1]])
            size = abs(step)
            if not (size < previous):
                break
            z2[0][z2[1]] = z2[0][z2[1]] - step
            if size <= 4.0 * eps * abs(z2[0][z2[1]]) or (i >= 8 and size > previous/2.0):
                break
            previous = size
    polish = f1
    _t3 = polished
    for _t4 in range(len(_t3)):
        z2 = (_t3, _t4)
        polish(z2)
    found = []
    for z3 in polished:
        residual = scaled_residual(coefficients, z3)
        if ((_isfinite(z3.real) and _isfinite(z3.imag)) and _isfinite(residual)) and residual <= 16.0 * float(degree) * eps:
            found.append(_agg(accepted_root(), ('z', 'radius', 'residual'), (z3, inclusion_radius(coefficients, z3), residual,)))
    _sort((found, 0), (found, len(found)), (lambda a, b: by_real(a.z, b.z)))
    unique = []
    largest_radius = 0.0
    for c3 in found:
        copy2 = False
        k4 = len(unique)
        while (k4, k4 := (k4 - 1) & 0xffffffffffffffff)[0] > 0 and c3.z.real - (unique[k4].z).real <= c3.radius + largest_radius:
            if abs(c3.z - unique[k4].z) <= c3.radius + unique[k4].radius:
                if c3.residual < unique[k4].residual:
                    unique[k4] = _cp(c3)
                copy2 = True
                break
        if not copy2:
            unique.append(_cp(c3))
            largest_radius = max(largest_radius, c3.radius)
    roots = []
    for c4 in unique:
        roots.append(c4.z)
    if len(roots) != degree:
        roots = aberth(_slice((coefficients, 0), (coefficients, len(coefficients))), _inf)
        acceptable = 16.0 * float(degree) * eps
        _t5 = roots
        for _t6 in range(len(_t5)):
            z4 = (_t5, _t6)
            candidate_v = [z4[0][z4[1]]]
            polish((candidate_v, 0))
            after = scaled_residual(coefficients, candidate_v[0])
            if after <= acceptable or after <= scaled_residual(coefficients, z4[0][z4[1]]):
                z4[0][z4[1]] = candidate_v[0]
    radii = [0.0]*len(roots)
    for k5 in range(len(roots)):
        radii[k5] = inclusion_radius(coefficients, roots[k5])
    snapped = _cp(roots)
    for k6 in range(len(roots)):
        z5 = roots[k6]
        if z5.imag == 0.0 or not (abs(z5.imag) <= radii[k6]):
            continue
        if abs(z5.imag) <= eps * abs(z5.real):
            snapped[k6] = complex(z5.real)
            continue
        isolated = True
        j2 = 0
        while j2 < len(roots) and isolated:
            if j2 != k6 and abs(roots[j2] - z5) <= radii[j2] + radii[k6]:
                isolated = False
            j2 += 1
        if isolated and scaled_residual(coefficients, complex(z5.real)) <= scaled_residual(coefficients, z5):
            snapped[k6] = complex(z5.real)
    _swap(roots, snapped)
    _insert(roots, (roots, len(roots)), zero_roots, complex(0.0))
    return roots
class candidate():
    def __init__(self):
        self.z = 0j
        self.radius = 0.0
        self.residual = 0.0
class accepted_root():
    def __init__(self):
        self.z = 0j
        self.radius = 0.0
        self.residual = 0.0
def polynomial_roots(coefficients):
    return piecewise(_slice((coefficients, 0), (coefficients, len(coefficients))))

# names of other modules; imported last because the modules refer to each other
from ..special_functions.next import float_next_2
from ..tools.fft import fft

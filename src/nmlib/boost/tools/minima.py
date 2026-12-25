"""minima

(C) Copyright John Maddock 2006.

Translated from boost/math/tools/minima.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def brent_find_minima(f, min_v, max_, bits, max_iter):
    bits = min_(26, bits)
    tolerance = _ldexp(1.0, 1 - bits)
    x = 0.0
    w = 0.0
    v = 0.0
    u = 0.0
    delta = 0.0
    delta2 = 0.0
    fu = 0.0
    fv = 0.0
    fw = 0.0
    fx = 0.0
    mid = 0.0
    fract1 = 0.0
    fract2 = 0.0
    x = w = v = max_
    fw = fv = fx = f(x)
    delta2 = delta = 0.0
    count = max_iter[0][max_iter[1]]
    while True:
        mid = (min_v + max_)/2.0
        fract1 = tolerance * abs(x) + tolerance/4.0
        fract2 = 2.0 * fract1
        if abs(x - mid) <= fract2 - (max_ - min_v)/2.0:
            break
        if abs(delta2) > fract1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = 2.0 * (q - r)
            if q > 0.0:
                p = -p
            q = abs(q)
            td = delta2
            delta2 = delta
            if (abs(p) >= abs((q * td)/2.0) or p <= q * (min_v - x)) or p >= q * (max_ - x):
                delta2 = min_v - x if x >= mid else max_ - x
                delta = 0.3819659948348999 * delta2
            else:
                delta = _div(p, q)
                u = x + delta
                if u - min_v < fract2 or max_ - u < fract2:
                    delta = -abs(fract1) if mid - x < 0.0 else abs(fract1)
        else:
            delta2 = min_v - x if x >= mid else max_ - x
            delta = 0.3819659948348999 * delta2
        u = x + delta if abs(delta) >= fract1 else (x + abs(fract1) if delta > 0.0 else x - abs(fract1))
        fu = f(u)
        if fu <= fx:
            if u >= x:
                min_v = x
            else:
                max_ = x
            v = w
            w = x
            x = u
            fv = fw
            fw = fx
            fx = fu
        else:
            if u < x:
                min_v = u
            else:
                max_ = u
            if fu <= fw or w == x:
                v = w
                w = u
                fv = fw
                fw = fu
            elif (fu <= fv or v == x) or v == w:
                v = u
                fv = fu
        if not (count := (count - 1) & 0xffffffffffffffff) != 0: break
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return [x, fx]
def brent_find_minima_2(f, min_v, max_, bits, max_iter):
    bits = min_(26, bits)
    tolerance = _ldexp(1.0, 1 - bits)
    x = 0.0
    w = 0.0
    v = 0.0
    u = 0.0
    delta = 0.0
    delta2 = 0.0
    fu = 0.0
    fv = 0.0
    fw = 0.0
    fx = 0.0
    mid = 0.0
    fract1 = 0.0
    fract2 = 0.0
    x = w = v = max_
    fw = fv = fx = f(x)
    delta2 = delta = 0.0
    count = max_iter[0][max_iter[1]]
    while True:
        mid = (min_v + max_)/2.0
        fract1 = tolerance * abs(x) + tolerance/4.0
        fract2 = 2.0 * fract1
        if abs(x - mid) <= fract2 - (max_ - min_v)/2.0:
            break
        if abs(delta2) > fract1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = 2.0 * (q - r)
            if q > 0.0:
                p = -p
            q = abs(q)
            td = delta2
            delta2 = delta
            if (abs(p) >= abs((q * td)/2.0) or p <= q * (min_v - x)) or p >= q * (max_ - x):
                delta2 = min_v - x if x >= mid else max_ - x
                delta = 0.3819659948348999 * delta2
            else:
                delta = _div(p, q)
                u = x + delta
                if u - min_v < fract2 or max_ - u < fract2:
                    delta = -abs(fract1) if mid - x < 0.0 else abs(fract1)
        else:
            delta2 = min_v - x if x >= mid else max_ - x
            delta = 0.3819659948348999 * delta2
        u = x + delta if abs(delta) >= fract1 else (x + abs(fract1) if delta > 0.0 else x - abs(fract1))
        fu = f(u)
        if fu <= fx:
            if u >= x:
                min_v = x
            else:
                max_ = x
            v = w
            w = x
            x = u
            fv = fw
            fw = fx
            fx = fu
        else:
            if u < x:
                min_v = u
            else:
                max_ = u
            if fu <= fw or w == x:
                v = w
                w = u
                fv = fw
                fw = fu
            elif (fu <= fv or v == x) or v == w:
                v = u
                fv = fu
        if not (count := (count - 1) & 0xffffffffffffffff) != 0: break
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return [x, fx]
def brent_find_minima_3(f, min_v, max_, bits, max_iter):
    bits = min_(26, bits)
    tolerance = _ldexp(1.0, 1 - bits)
    x = 0.0
    w = 0.0
    v = 0.0
    u = 0.0
    delta = 0.0
    delta2 = 0.0
    fu = 0.0
    fv = 0.0
    fw = 0.0
    fx = 0.0
    mid = 0.0
    fract1 = 0.0
    fract2 = 0.0
    x = w = v = max_
    fw = fv = fx = f(x)
    delta2 = delta = 0.0
    count = max_iter[0][max_iter[1]]
    while True:
        mid = (min_v + max_)/2.0
        fract1 = tolerance * abs(x) + tolerance/4.0
        fract2 = 2.0 * fract1
        if abs(x - mid) <= fract2 - (max_ - min_v)/2.0:
            break
        if abs(delta2) > fract1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = 2.0 * (q - r)
            if q > 0.0:
                p = -p
            q = abs(q)
            td = delta2
            delta2 = delta
            if (abs(p) >= abs((q * td)/2.0) or p <= q * (min_v - x)) or p >= q * (max_ - x):
                delta2 = min_v - x if x >= mid else max_ - x
                delta = 0.3819659948348999 * delta2
            else:
                delta = _div(p, q)
                u = x + delta
                if u - min_v < fract2 or max_ - u < fract2:
                    delta = -abs(fract1) if mid - x < 0.0 else abs(fract1)
        else:
            delta2 = min_v - x if x >= mid else max_ - x
            delta = 0.3819659948348999 * delta2
        u = x + delta if abs(delta) >= fract1 else (x + abs(fract1) if delta > 0.0 else x - abs(fract1))
        fu = f(u)
        if fu <= fx:
            if u >= x:
                min_v = x
            else:
                max_ = x
            v = w
            w = x
            x = u
            fv = fw
            fw = fx
            fx = fu
        else:
            if u < x:
                min_v = u
            else:
                max_ = u
            if fu <= fw or w == x:
                v = w
                w = u
                fv = fw
                fw = fu
            elif (fu <= fv or v == x) or v == w:
                v = u
                fv = fu
        if not (count := (count - 1) & 0xffffffffffffffff) != 0: break
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return [x, fx]
def brent_find_minima_4(f, min_v, max_, bits, max_iter):
    bits = min_(26, bits)
    tolerance = _ldexp(1.0, 1 - bits)
    x = 0.0
    w = 0.0
    v = 0.0
    u = 0.0
    delta = 0.0
    delta2 = 0.0
    fu = 0.0
    fv = 0.0
    fw = 0.0
    fx = 0.0
    mid = 0.0
    fract1 = 0.0
    fract2 = 0.0
    x = w = v = max_
    fw = fv = fx = f(x)
    delta2 = delta = 0.0
    count = max_iter[0][max_iter[1]]
    while True:
        mid = (min_v + max_)/2.0
        fract1 = tolerance * abs(x) + tolerance/4.0
        fract2 = 2.0 * fract1
        if abs(x - mid) <= fract2 - (max_ - min_v)/2.0:
            break
        if abs(delta2) > fract1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = 2.0 * (q - r)
            if q > 0.0:
                p = -p
            q = abs(q)
            td = delta2
            delta2 = delta
            if (abs(p) >= abs((q * td)/2.0) or p <= q * (min_v - x)) or p >= q * (max_ - x):
                delta2 = min_v - x if x >= mid else max_ - x
                delta = 0.3819659948348999 * delta2
            else:
                delta = _div(p, q)
                u = x + delta
                if u - min_v < fract2 or max_ - u < fract2:
                    delta = -abs(fract1) if mid - x < 0.0 else abs(fract1)
        else:
            delta2 = min_v - x if x >= mid else max_ - x
            delta = 0.3819659948348999 * delta2
        u = x + delta if abs(delta) >= fract1 else (x + abs(fract1) if delta > 0.0 else x - abs(fract1))
        fu = f(u)
        if fu <= fx:
            if u >= x:
                min_v = x
            else:
                max_ = x
            v = w
            w = x
            x = u
            fv = fw
            fw = fx
            fx = fu
        else:
            if u < x:
                min_v = u
            else:
                max_ = u
            if fu <= fw or w == x:
                v = w
                w = u
                fv = fw
                fw = fu
            elif (fu <= fv or v == x) or v == w:
                v = u
                fv = fu
        if not (count := (count - 1) & 0xffffffffffffffff) != 0: break
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return [x, fx]
def brent_find_minima_5(f, min_v, max_, bits, max_iter):
    bits = min_(26, bits)
    tolerance = _ldexp(1.0, 1 - bits)
    x = 0.0
    w = 0.0
    v = 0.0
    u = 0.0
    delta = 0.0
    delta2 = 0.0
    fu = 0.0
    fv = 0.0
    fw = 0.0
    fx = 0.0
    mid = 0.0
    fract1 = 0.0
    fract2 = 0.0
    x = w = v = max_
    fw = fv = fx = f(x)
    delta2 = delta = 0.0
    count = max_iter[0][max_iter[1]]
    while True:
        mid = (min_v + max_)/2.0
        fract1 = tolerance * abs(x) + tolerance/4.0
        fract2 = 2.0 * fract1
        if abs(x - mid) <= fract2 - (max_ - min_v)/2.0:
            break
        if abs(delta2) > fract1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = 2.0 * (q - r)
            if q > 0.0:
                p = -p
            q = abs(q)
            td = delta2
            delta2 = delta
            if (abs(p) >= abs((q * td)/2.0) or p <= q * (min_v - x)) or p >= q * (max_ - x):
                delta2 = min_v - x if x >= mid else max_ - x
                delta = 0.3819659948348999 * delta2
            else:
                delta = _div(p, q)
                u = x + delta
                if u - min_v < fract2 or max_ - u < fract2:
                    delta = -abs(fract1) if mid - x < 0.0 else abs(fract1)
        else:
            delta2 = min_v - x if x >= mid else max_ - x
            delta = 0.3819659948348999 * delta2
        u = x + delta if abs(delta) >= fract1 else (x + abs(fract1) if delta > 0.0 else x - abs(fract1))
        fu = f(u)
        if fu <= fx:
            if u >= x:
                min_v = x
            else:
                max_ = x
            v = w
            w = x
            x = u
            fv = fw
            fw = fx
            fx = fu
        else:
            if u < x:
                min_v = u
            else:
                max_ = u
            if fu <= fw or w == x:
                v = w
                w = u
                fv = fw
                fw = fu
            elif (fu <= fv or v == x) or v == w:
                v = u
                fv = fu
        if not (count := (count - 1) & 0xffffffffffffffff) != 0: break
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return [x, fx]

# names of other modules; imported last because the modules refer to each other
from ..tools.utility import min_

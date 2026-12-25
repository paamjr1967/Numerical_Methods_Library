"""fraction

(C) Copyright John Maddock 2005-2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/tools/fraction.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def fraction_traits_pair_a(v):
    return v[0]
def fraction_traits_pair_b(v):
    return v[1]
def tiny_value_get():
    return 3.5601181736115222e-307
def continued_fraction_b_impl(g, factor, max_terms):
    zero = 0
    one = 1
    tiny = tiny_value_get()
    terminator = abs(factor)
    v = g()
    f = 0.0
    C = 0.0
    D = 0.0
    delta = 0.0
    f = fraction_traits_pair_b(v)
    if f == 0.0:
        f = tiny
    C = f
    D = 0.0
    counter = max_terms[0][max_terms[1]]
    while True:
        v = g()
        D = fraction_traits_pair_b(v) + fraction_traits_pair_a(v) * D
        if D == 0.0:
            D = tiny
        C = fraction_traits_pair_b(v) + _div(fraction_traits_pair_a(v), C)
        if C == 0.0:
            C = tiny
        D = _div(1.0, D)
        delta = C * D
        f = f * delta
        if not (abs(delta - 1.0) > terminator and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return f
def continued_fraction_b_impl_2(g, factor, max_terms):
    zero = 0
    one = 1
    tiny = tiny_value_get()
    terminator = abs(factor)
    v = g()
    f = 0.0
    C = 0.0
    D = 0.0
    delta = 0.0
    f = fraction_traits_pair_b(v)
    if f == 0.0:
        f = tiny
    C = f
    D = 0.0
    counter = max_terms[0][max_terms[1]]
    while True:
        v = g()
        D = fraction_traits_pair_b(v) + fraction_traits_pair_a(v) * D
        if D == 0.0:
            D = tiny
        C = fraction_traits_pair_b(v) + _div(fraction_traits_pair_a(v), C)
        if C == 0.0:
            C = tiny
        D = _div(1.0, D)
        delta = C * D
        f = f * delta
        if not (abs(delta - 1.0) > terminator and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return f
def continued_fraction_b_impl_3(g, factor, max_terms):
    zero = 0
    one = 1
    tiny = tiny_value_get()
    terminator = abs(factor)
    v = g()
    f = 0.0
    C = 0.0
    D = 0.0
    delta = 0.0
    f = fraction_traits_pair_b(v)
    if f == 0.0:
        f = tiny
    C = f
    D = 0.0
    counter = max_terms[0][max_terms[1]]
    while True:
        v = g()
        D = fraction_traits_pair_b(v) + fraction_traits_pair_a(v) * D
        if D == 0.0:
            D = tiny
        C = fraction_traits_pair_b(v) + _div(fraction_traits_pair_a(v), C)
        if C == 0.0:
            C = tiny
        D = _div(1.0, D)
        delta = C * D
        f = f * delta
        if not (abs(delta - 1.0) > terminator and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return f
def continued_fraction_b_impl_4(g, factor, max_terms):
    zero = 0
    one = 1
    tiny = tiny_value_get()
    terminator = abs(factor)
    v = g()
    f = 0.0
    C = 0.0
    D = 0.0
    delta = 0.0
    f = fraction_traits_pair_b(v)
    if f == 0.0:
        f = tiny
    C = f
    D = 0.0
    counter = max_terms[0][max_terms[1]]
    while True:
        v = g()
        D = fraction_traits_pair_b(v) + fraction_traits_pair_a(v) * D
        if D == 0.0:
            D = tiny
        C = fraction_traits_pair_b(v) + _div(fraction_traits_pair_a(v), C)
        if C == 0.0:
            C = tiny
        D = _div(1.0, D)
        delta = C * D
        f = f * delta
        if not (abs(delta - 1.0) > terminator and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return f
def continued_fraction_b_impl_5(g, factor, max_terms):
    zero = 0
    one = 1
    tiny = tiny_value_get()
    terminator = abs(factor)
    v = g()
    f = 0.0
    C = 0.0
    D = 0.0
    delta = 0.0
    f = fraction_traits_pair_b(v)
    if f == 0.0:
        f = tiny
    C = f
    D = 0.0
    counter = max_terms[0][max_terms[1]]
    while True:
        v = g()
        D = fraction_traits_pair_b(v) + fraction_traits_pair_a(v) * D
        if D == 0.0:
            D = tiny
        C = fraction_traits_pair_b(v) + _div(fraction_traits_pair_a(v), C)
        if C == 0.0:
            C = tiny
        D = _div(1.0, D)
        delta = C * D
        f = f * delta
        if not (abs(delta - 1.0) > terminator and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return f
def continued_fraction_b(g, factor, max_terms):
    return continued_fraction_b_impl(g, factor, max_terms)
def continued_fraction_b_2(g, factor, max_terms):
    return continued_fraction_b_impl_2(g, factor, max_terms)
def continued_fraction_b_3(g, factor, max_terms):
    return continued_fraction_b_impl_3(g, factor, max_terms)
def continued_fraction_b_4(g, factor, max_terms):
    return continued_fraction_b_impl_4(g, factor, max_terms)
def continued_fraction_b_5(g, factor, max_terms):
    return continued_fraction_b_impl_5(g, factor, max_terms)
def continued_fraction_a_impl(g, factor, max_terms):
    zero = 0
    one = 1
    tiny = tiny_value_get()
    terminator = abs(factor)
    v = g()
    f = 0.0
    C = 0.0
    D = 0.0
    delta = 0.0
    a0 = 0.0
    f = fraction_traits_pair_b(v)
    a0 = fraction_traits_pair_a(v)
    if f == 0.0:
        f = tiny
    C = f
    D = 0.0
    counter = max_terms[0][max_terms[1]]
    while True:
        v = g()
        D = fraction_traits_pair_b(v) + fraction_traits_pair_a(v) * D
        if D == 0.0:
            D = tiny
        C = fraction_traits_pair_b(v) + _div(fraction_traits_pair_a(v), C)
        if C == 0.0:
            C = tiny
        D = _div(1.0, D)
        delta = C * D
        f = f * delta
        if not (abs(delta - 1.0) > terminator and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return _div(a0, f)
def continued_fraction_a_impl_2(g, factor, max_terms):
    zero = 0
    one = 1
    tiny = tiny_value_get()
    terminator = abs(factor)
    v = g()
    f = 0.0
    C = 0.0
    D = 0.0
    delta = 0.0
    a0 = 0.0
    f = fraction_traits_pair_b(v)
    a0 = fraction_traits_pair_a(v)
    if f == 0.0:
        f = tiny
    C = f
    D = 0.0
    counter = max_terms[0][max_terms[1]]
    while True:
        v = g()
        D = fraction_traits_pair_b(v) + fraction_traits_pair_a(v) * D
        if D == 0.0:
            D = tiny
        C = fraction_traits_pair_b(v) + _div(fraction_traits_pair_a(v), C)
        if C == 0.0:
            C = tiny
        D = _div(1.0, D)
        delta = C * D
        f = f * delta
        if not (abs(delta - 1.0) > terminator and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return _div(a0, f)
def continued_fraction_a_impl_3(g, factor, max_terms):
    zero = 0
    one = 1
    tiny = tiny_value_get()
    terminator = abs(factor)
    v = g()
    f = 0.0
    C = 0.0
    D = 0.0
    delta = 0.0
    a0 = 0.0
    f = fraction_traits_pair_b(v)
    a0 = fraction_traits_pair_a(v)
    if f == 0.0:
        f = tiny
    C = f
    D = 0.0
    counter = max_terms[0][max_terms[1]]
    while True:
        v = g()
        D = fraction_traits_pair_b(v) + fraction_traits_pair_a(v) * D
        if D == 0.0:
            D = tiny
        C = fraction_traits_pair_b(v) + _div(fraction_traits_pair_a(v), C)
        if C == 0.0:
            C = tiny
        D = _div(1.0, D)
        delta = C * D
        f = f * delta
        if not (abs(delta - 1.0) > terminator and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return _div(a0, f)
def continued_fraction_a_impl_4(g, factor, max_terms):
    zero = 0
    one = 1
    tiny = tiny_value_get()
    terminator = abs(factor)
    v = g()
    f = 0.0
    C = 0.0
    D = 0.0
    delta = 0.0
    a0 = 0.0
    f = fraction_traits_pair_b(v)
    a0 = fraction_traits_pair_a(v)
    if f == 0.0:
        f = tiny
    C = f
    D = 0.0
    counter = max_terms[0][max_terms[1]]
    while True:
        v = g()
        D = fraction_traits_pair_b(v) + fraction_traits_pair_a(v) * D
        if D == 0.0:
            D = tiny
        C = fraction_traits_pair_b(v) + _div(fraction_traits_pair_a(v), C)
        if C == 0.0:
            C = tiny
        D = _div(1.0, D)
        delta = C * D
        f = f * delta
        if not (abs(delta - 1.0) > terminator and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return _div(a0, f)
def continued_fraction_a_impl_5(g, factor, max_terms):
    zero = 0
    one = 1
    tiny = tiny_value_get()
    terminator = abs(factor)
    v = g()
    f = 0.0
    C = 0.0
    D = 0.0
    delta = 0.0
    a0 = 0.0
    f = fraction_traits_pair_b(v)
    a0 = fraction_traits_pair_a(v)
    if f == 0.0:
        f = tiny
    C = f
    D = 0.0
    counter = max_terms[0][max_terms[1]]
    while True:
        v = g()
        D = fraction_traits_pair_b(v) + fraction_traits_pair_a(v) * D
        if D == 0.0:
            D = tiny
        C = fraction_traits_pair_b(v) + _div(fraction_traits_pair_a(v), C)
        if C == 0.0:
            C = tiny
        D = _div(1.0, D)
        delta = C * D
        f = f * delta
        if not (abs(delta - 1.0) > terminator and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return _div(a0, f)
def continued_fraction_a_impl_6(g, factor, max_terms):
    zero = 0
    one = 1
    tiny = tiny_value_get()
    terminator = abs(factor)
    v = g()
    f = 0.0
    C = 0.0
    D = 0.0
    delta = 0.0
    a0 = 0.0
    f = fraction_traits_pair_b(v)
    a0 = fraction_traits_pair_a(v)
    if f == 0.0:
        f = tiny
    C = f
    D = 0.0
    counter = max_terms[0][max_terms[1]]
    while True:
        v = g()
        D = fraction_traits_pair_b(v) + fraction_traits_pair_a(v) * D
        if D == 0.0:
            D = tiny
        C = fraction_traits_pair_b(v) + _div(fraction_traits_pair_a(v), C)
        if C == 0.0:
            C = tiny
        D = _div(1.0, D)
        delta = C * D
        f = f * delta
        if not (abs(delta - 1.0) > terminator and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return _div(a0, f)
def continued_fraction_a_impl_7(g, factor, max_terms):
    zero = 0
    one = 1
    tiny = tiny_value_get()
    terminator = abs(factor)
    v = g()
    f = 0.0
    C = 0.0
    D = 0.0
    delta = 0.0
    a0 = 0.0
    f = fraction_traits_pair_b(v)
    a0 = fraction_traits_pair_a(v)
    if f == 0.0:
        f = tiny
    C = f
    D = 0.0
    counter = max_terms[0][max_terms[1]]
    while True:
        v = g()
        D = fraction_traits_pair_b(v) + fraction_traits_pair_a(v) * D
        if D == 0.0:
            D = tiny
        C = fraction_traits_pair_b(v) + _div(fraction_traits_pair_a(v), C)
        if C == 0.0:
            C = tiny
        D = _div(1.0, D)
        delta = C * D
        f = f * delta
        if not (abs(delta - 1.0) > terminator and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return _div(a0, f)
def continued_fraction_a_impl_8(g, factor, max_terms):
    zero = 0
    one = 1
    tiny = tiny_value_get()
    terminator = abs(factor)
    v = g()
    f = 0.0
    C = 0.0
    D = 0.0
    delta = 0.0
    a0 = 0.0
    f = fraction_traits_pair_b(v)
    a0 = fraction_traits_pair_a(v)
    if f == 0.0:
        f = tiny
    C = f
    D = 0.0
    counter = max_terms[0][max_terms[1]]
    while True:
        v = g()
        D = fraction_traits_pair_b(v) + fraction_traits_pair_a(v) * D
        if D == 0.0:
            D = tiny
        C = fraction_traits_pair_b(v) + _div(fraction_traits_pair_a(v), C)
        if C == 0.0:
            C = tiny
        D = _div(1.0, D)
        delta = C * D
        f = f * delta
        if not (abs(delta - 1.0) > terminator and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return _div(a0, f)
def continued_fraction_a(g, factor, max_terms):
    return continued_fraction_a_impl_2(g, factor, max_terms)
def continued_fraction_a_2(g, factor, max_terms):
    return continued_fraction_a_impl_3(g, factor, max_terms)
def continued_fraction_a_3(g, factor, max_terms):
    return continued_fraction_a_impl_4(g, factor, max_terms)
def continued_fraction_a_4(g, factor, max_terms):
    return continued_fraction_a_impl_5(g, factor, max_terms)
def continued_fraction_a_5(g, factor, max_terms):
    return continued_fraction_a_impl_6(g, factor, max_terms)
def continued_fraction_a_6(g, factor, max_terms):
    return continued_fraction_a_impl_7(g, factor, max_terms)
def continued_fraction_a_7(g, factor, max_terms):
    return continued_fraction_a_impl_8(g, factor, max_terms)
def continued_fraction_a_8(g, factor):
    max_iter = [18446744073709551615]
    return continued_fraction_a_impl(g, factor, (max_iter, 0))

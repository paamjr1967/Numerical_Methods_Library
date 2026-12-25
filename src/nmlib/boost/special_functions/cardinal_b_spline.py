"""cardinal_b_spline

(C) Copyright Nick Thompson 2019.

Translated from boost/math/special_functions/cardinal_b_spline.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def B1(x):
    if x < 0.0:
        return B1(-x)
    if x < 1.0:
        return 1.0 - x
    return 0.0
def cardinal_b_spline(x):
    if x < 0.0:
        return cardinal_b_spline(-x)
    if x < 0.5:
        return 1.0
    if x == 0.5:
        return 0.5
    return 0.0
def cardinal_b_spline_2(x):
    if x < 0.0:
        return cardinal_b_spline_2(-x)
    return B1(x)
def cardinal_b_spline_3(x):
    if x < 0.0:
        return cardinal_b_spline_3(-x)
    supp_max = 1.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*2
    z = x + 1.0 - supp_max
    for i in range(2):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 3):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((2 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[0]
def cardinal_b_spline_4(x):
    if x < 0.0:
        return cardinal_b_spline_4(-x)
    supp_max = 2.0
    if x >= supp_max:
        return 0.0
    v = [0.0]*3
    z = x + 1.0 - supp_max
    for i in range(3):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 4):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((3 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[0]
def cardinal_b_spline_5(x):
    if x < 0.0:
        return cardinal_b_spline_5(-x)
    supp_max = 2.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*4
    z = x + 1.0 - supp_max
    for i in range(4):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 5):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((4 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[0]
def cardinal_b_spline_6(x):
    if x < 0.0:
        return cardinal_b_spline_6(-x)
    supp_max = 3.0
    if x >= supp_max:
        return 0.0
    v = [0.0]*5
    z = x + 1.0 - supp_max
    for i in range(5):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 6):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((5 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[0]
def cardinal_b_spline_7(x):
    if x < 0.0:
        return cardinal_b_spline_7(-x)
    supp_max = 3.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*6
    z = x + 1.0 - supp_max
    for i in range(6):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 7):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((6 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[0]
def cardinal_b_spline_8(x):
    if x < 0.0:
        return cardinal_b_spline_8(-x)
    supp_max = 4.0
    if x >= supp_max:
        return 0.0
    v = [0.0]*7
    z = x + 1.0 - supp_max
    for i in range(7):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 8):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((7 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[0]
def cardinal_b_spline_9(x):
    if x < 0.0:
        return cardinal_b_spline_9(-x)
    supp_max = 4.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*8
    z = x + 1.0 - supp_max
    for i in range(8):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 9):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((8 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[0]
def cardinal_b_spline_10(x):
    if x < 0.0:
        return cardinal_b_spline_10(-x)
    supp_max = 5.0
    if x >= supp_max:
        return 0.0
    v = [0.0]*9
    z = x + 1.0 - supp_max
    for i in range(9):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 10):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((9 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[0]
def cardinal_b_spline_11(x):
    if x < 0.0:
        return cardinal_b_spline_11(-x)
    supp_max = 5.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*10
    z = x + 1.0 - supp_max
    for i in range(10):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 11):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((10 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[0]
def cardinal_b_spline_prime(x):
    if x < 0.0:
        return -cardinal_b_spline_prime(-x)
    supp_max = 1.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*2
    z = x + 1.0 - supp_max
    for i in range(2):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 2):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((2 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[1] - v[0]
def cardinal_b_spline_prime_2(x):
    if x < 0.0:
        return -cardinal_b_spline_prime_2(-x)
    supp_max = 2.0
    if x >= supp_max:
        return 0.0
    v = [0.0]*3
    z = x + 1.0 - supp_max
    for i in range(3):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 3):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((3 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[1] - v[0]
def cardinal_b_spline_prime_3(x):
    if x < 0.0:
        return -cardinal_b_spline_prime_3(-x)
    supp_max = 2.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*4
    z = x + 1.0 - supp_max
    for i in range(4):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 4):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((4 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[1] - v[0]
def cardinal_b_spline_prime_4(x):
    if x < 0.0:
        return -cardinal_b_spline_prime_4(-x)
    supp_max = 3.0
    if x >= supp_max:
        return 0.0
    v = [0.0]*5
    z = x + 1.0 - supp_max
    for i in range(5):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 5):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((5 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[1] - v[0]
def cardinal_b_spline_prime_5(x):
    if x < 0.0:
        return -cardinal_b_spline_prime_5(-x)
    supp_max = 3.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*6
    z = x + 1.0 - supp_max
    for i in range(6):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 6):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((6 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[1] - v[0]
def cardinal_b_spline_prime_6(x):
    if x < 0.0:
        return -cardinal_b_spline_prime_6(-x)
    supp_max = 4.0
    if x >= supp_max:
        return 0.0
    v = [0.0]*7
    z = x + 1.0 - supp_max
    for i in range(7):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 7):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((7 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[1] - v[0]
def cardinal_b_spline_prime_7(x):
    if x < 0.0:
        return -cardinal_b_spline_prime_7(-x)
    supp_max = 4.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*8
    z = x + 1.0 - supp_max
    for i in range(8):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 8):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((8 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[1] - v[0]
def cardinal_b_spline_prime_8(x):
    if x < 0.0:
        return -cardinal_b_spline_prime_8(-x)
    supp_max = 5.0
    if x >= supp_max:
        return 0.0
    v = [0.0]*9
    z = x + 1.0 - supp_max
    for i in range(9):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 9):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((9 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[1] - v[0]
def cardinal_b_spline_prime_9(x):
    if x < 0.0:
        return -cardinal_b_spline_prime_9(-x)
    supp_max = 5.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*10
    z = x + 1.0 - supp_max
    for i in range(10):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 10):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((10 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[1] - v[0]
def cardinal_b_spline_double_prime(x):
    if x < 0.0:
        return cardinal_b_spline_double_prime(-x)
    supp_max = 2.0
    if x >= supp_max:
        return 0.0
    v = [0.0]*3
    z = x + 1.0 - supp_max
    for i in range(3):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 2):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((3 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[2] - 2.0 * v[1] + v[0]
def cardinal_b_spline_double_prime_2(x):
    if x < 0.0:
        return cardinal_b_spline_double_prime_2(-x)
    supp_max = 2.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*4
    z = x + 1.0 - supp_max
    for i in range(4):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 3):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((4 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[2] - 2.0 * v[1] + v[0]
def cardinal_b_spline_double_prime_3(x):
    if x < 0.0:
        return cardinal_b_spline_double_prime_3(-x)
    supp_max = 3.0
    if x >= supp_max:
        return 0.0
    v = [0.0]*5
    z = x + 1.0 - supp_max
    for i in range(5):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 4):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((5 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[2] - 2.0 * v[1] + v[0]
def cardinal_b_spline_double_prime_4(x):
    if x < 0.0:
        return cardinal_b_spline_double_prime_4(-x)
    supp_max = 3.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*6
    z = x + 1.0 - supp_max
    for i in range(6):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 5):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((6 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[2] - 2.0 * v[1] + v[0]
def cardinal_b_spline_double_prime_5(x):
    if x < 0.0:
        return cardinal_b_spline_double_prime_5(-x)
    supp_max = 4.0
    if x >= supp_max:
        return 0.0
    v = [0.0]*7
    z = x + 1.0 - supp_max
    for i in range(7):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 6):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((7 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[2] - 2.0 * v[1] + v[0]
def cardinal_b_spline_double_prime_6(x):
    if x < 0.0:
        return cardinal_b_spline_double_prime_6(-x)
    supp_max = 4.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*8
    z = x + 1.0 - supp_max
    for i in range(8):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 7):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((8 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[2] - 2.0 * v[1] + v[0]
def cardinal_b_spline_double_prime_7(x):
    if x < 0.0:
        return cardinal_b_spline_double_prime_7(-x)
    supp_max = 5.0
    if x >= supp_max:
        return 0.0
    v = [0.0]*9
    z = x + 1.0 - supp_max
    for i in range(9):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 8):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((9 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[2] - 2.0 * v[1] + v[0]
def cardinal_b_spline_double_prime_8(x):
    if x < 0.0:
        return cardinal_b_spline_double_prime_8(-x)
    supp_max = 5.5
    if x >= supp_max:
        return 0.0
    v = [0.0]*10
    z = x + 1.0 - supp_max
    for i in range(10):
        v[i] = B1(z)
        z += 1.0
    smx = supp_max - x
    for j in range(2, 9):
        a = float(j + 1) - smx
        b = smx
        for k in range(0, ((10 - j) & 0xffffffff) + 1):
            v[k] = _div(a * v[k + 1] + b * v[k], float(j))
            a += 1.0
            b -= 1.0
    return v[2] - 2.0 * v[1] + v[0]
def forward_cardinal_b_spline(x):
    return cardinal_b_spline(x - 0.5)
def forward_cardinal_b_spline_2(x):
    return cardinal_b_spline_2(x - 1.0)
def forward_cardinal_b_spline_3(x):
    return cardinal_b_spline_3(x - 1.5)
def forward_cardinal_b_spline_4(x):
    return cardinal_b_spline_4(x - 2.0)
def forward_cardinal_b_spline_5(x):
    return cardinal_b_spline_5(x - 2.5)
def forward_cardinal_b_spline_6(x):
    return cardinal_b_spline_6(x - 3.0)
def forward_cardinal_b_spline_7(x):
    return cardinal_b_spline_7(x - 3.5)
def forward_cardinal_b_spline_8(x):
    return cardinal_b_spline_8(x - 4.0)
def forward_cardinal_b_spline_9(x):
    return cardinal_b_spline_9(x - 4.5)
def forward_cardinal_b_spline_10(x):
    return cardinal_b_spline_10(x - 5.0)
def forward_cardinal_b_spline_11(x):
    return cardinal_b_spline_11(x - 5.5)

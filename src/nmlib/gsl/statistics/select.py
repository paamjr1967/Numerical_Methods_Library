"""Translated from statistics/select.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_stats_select(data, stride, n, k):
    data_b, data_o = data or _N
    if n == 0:
        gsl_error('array size must be positive', 19)
        return 0.0
    else:
        left = 0
        right = n - 1 & 18446744073709551615
        while True:
            if right <= left + 1:
                if right == left + 1 and data_b[data_o + right * stride] < data_b[data_o + left * stride]:
                    tmp = data_b[data_o + right * stride]
                    data_b[data_o + right * stride] = data_b[data_o + left * stride]
                    data_b[data_o + left * stride] = tmp
                return data_b[data_o + k * stride]
            else:
                mid = left + right >> 1
                tmp = data_b[data_o + (left + 1) * stride]
                data_b[data_o + (left + 1) * stride] = data_b[data_o + mid * stride]
                data_b[data_o + mid * stride] = tmp
                if data_b[data_o + left * stride] > data_b[data_o + right * stride]:
                    tmp = data_b[data_o + right * stride]
                    data_b[data_o + right * stride] = data_b[data_o + left * stride]
                    data_b[data_o + left * stride] = tmp
                if data_b[data_o + (left + 1) * stride] > data_b[data_o + right * stride]:
                    tmp = data_b[data_o + right * stride]
                    data_b[data_o + right * stride] = data_b[data_o + (left + 1) * stride]
                    data_b[data_o + (left + 1) * stride] = tmp
                if data_b[data_o + left * stride] > data_b[data_o + (left + 1) * stride]:
                    tmp = data_b[data_o + (left + 1) * stride]
                    data_b[data_o + (left + 1) * stride] = data_b[data_o + left * stride]
                    data_b[data_o + left * stride] = tmp
                i = left + 1
                j = right
                pivot = data_b[data_o + (left + 1) * stride]
                while True:
                    while True:
                        i += 1
                        if not data_b[data_o + i * stride] < pivot:
                            break
                    while True:
                        j = j - 1 & 18446744073709551615
                        if not data_b[data_o + j * stride] > pivot:
                            break
                    if j < i:
                        break
                    tmp = data_b[data_o + j * stride]
                    data_b[data_o + j * stride] = data_b[data_o + i * stride]
                    data_b[data_o + i * stride] = tmp
                data_b[data_o + (left + 1) * stride] = data_b[data_o + j * stride]
                data_b[data_o + j * stride] = pivot
                if j >= k:
                    right = j - 1 & 18446744073709551615
                if j <= k:
                    left = i
        gsl_error('select error', -1)
        return 0.0

def gsl_stats_int_select(data, stride, n, k):
    data_b, data_o = data or _N
    if n == 0:
        gsl_error('array size must be positive', 19)
        return 0
    else:
        left = 0
        right = n - 1 & 18446744073709551615
        while True:
            if right <= left + 1:
                if right == left + 1 and data_b[data_o + right * stride] < data_b[data_o + left * stride]:
                    tmp = data_b[data_o + right * stride]
                    data_b[data_o + right * stride] = data_b[data_o + left * stride]
                    data_b[data_o + left * stride] = tmp
                return data_b[data_o + k * stride]
            else:
                mid = left + right >> 1
                tmp = data_b[data_o + (left + 1) * stride]
                data_b[data_o + (left + 1) * stride] = data_b[data_o + mid * stride]
                data_b[data_o + mid * stride] = tmp
                if data_b[data_o + left * stride] > data_b[data_o + right * stride]:
                    tmp = data_b[data_o + right * stride]
                    data_b[data_o + right * stride] = data_b[data_o + left * stride]
                    data_b[data_o + left * stride] = tmp
                if data_b[data_o + (left + 1) * stride] > data_b[data_o + right * stride]:
                    tmp = data_b[data_o + right * stride]
                    data_b[data_o + right * stride] = data_b[data_o + (left + 1) * stride]
                    data_b[data_o + (left + 1) * stride] = tmp
                if data_b[data_o + left * stride] > data_b[data_o + (left + 1) * stride]:
                    tmp = data_b[data_o + (left + 1) * stride]
                    data_b[data_o + (left + 1) * stride] = data_b[data_o + left * stride]
                    data_b[data_o + left * stride] = tmp
                i = left + 1
                j = right
                pivot = data_b[data_o + (left + 1) * stride]
                while True:
                    while True:
                        i += 1
                        if not data_b[data_o + i * stride] < pivot:
                            break
                    while True:
                        j = j - 1 & 18446744073709551615
                        if not data_b[data_o + j * stride] > pivot:
                            break
                    if j < i:
                        break
                    tmp = data_b[data_o + j * stride]
                    data_b[data_o + j * stride] = data_b[data_o + i * stride]
                    data_b[data_o + i * stride] = tmp
                data_b[data_o + (left + 1) * stride] = data_b[data_o + j * stride]
                data_b[data_o + j * stride] = pivot
                if j >= k:
                    right = j - 1 & 18446744073709551615
                if j <= k:
                    left = i
        gsl_error('select error', -1)
        return 0
from .._err import gsl_error

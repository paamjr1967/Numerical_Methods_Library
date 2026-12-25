"""daubechies

Copyright Nick Thompson, John Maddock 2020

Translated from boost/math/filters/daubechies.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def daubechies_scaling_filter():
    return [0.48296291314453416, 0.8365163037378079, 0.2241438680420134, -0.12940952255126037]
def daubechies_scaling_filter_2():
    return [0.33267055295008263, 0.8068915093110925, 0.45987750211849154, -0.13501102001025458, -0.08544127388202666, 0.03522629188570953]
def daubechies_scaling_filter_3():
    return [0.2303778133088965, 0.7148465705529157, 0.6308807679298589, -0.027983769416859854, -0.18703481171909309, 0.030841381835560764, 0.0328830116668852, -0.010597401785069032]
def daubechies_scaling_filter_4():
    return [0.16010239797419293, 0.6038292697971896, 0.7243085284377729, 0.13842814590132074, -0.24229488706638203, -0.032244869584638375, 0.07757149384004572, -0.006241490212798274, -0.012580751999081999, 0.0033357252854737712]
def daubechies_scaling_filter_5():
    return [0.11154074335010947, 0.49462389039845306, 0.7511339080210954, 0.31525035170919763, -0.22626469396543983, -0.12976686756726194, 0.09750160558732304, 0.027522865530305727, -0.03158203931748603, 0.0005538422011614961, 0.004777257510945511, -0.0010773010853084796]
def daubechies_scaling_filter_6():
    return [0.05441584224310401, 0.31287159091429995, 0.6756307362972898, 0.5853546836542067, -0.015829105256349306, -0.2840155429615469, 0.0004724845739132828, 0.12874742662047847, -0.017369301001807547, -0.044088253930794755, 0.013981027917398282, 0.008746094047405777, -0.004870352993451574, -0.00039174037337694705, 0.0006754494064505693, -0.00011747678412476953]
def daubechies_scaling_filter_7():
    return [0.026670057900555554, 0.1881768000776915, 0.5272011889317256, 0.6884590394536035, 0.2811723436605775, -0.24984642432731538, -0.19594627437737705, 0.12736934033579325, 0.09305736460357235, -0.07139414716639708, -0.029457536821875813, 0.033212674059341, 0.0036065535669561697, -0.010733175483330575, 0.001395351747052901, 0.001992405295185056, -0.0006858566949597116, -0.00011646685512928545, 9.358867032006959e-05, -1.3264202894521244e-05]
def daubechies_wavelet_filter():
    g = [0.0]*4
    h = daubechies_scaling_filter()
    i = 0
    while i < 4:
        g[i] = h[((4 - i) & 0xffffffffffffffff) - 1]
        g[i + 1] = -h[((4 - i) & 0xffffffffffffffff) - 2]
        i = i + 2
    return g
def daubechies_wavelet_filter_2():
    g = [0.0]*6
    h = daubechies_scaling_filter_2()
    i = 0
    while i < 6:
        g[i] = h[((6 - i) & 0xffffffffffffffff) - 1]
        g[i + 1] = -h[((6 - i) & 0xffffffffffffffff) - 2]
        i = i + 2
    return g
def daubechies_wavelet_filter_3():
    g = [0.0]*8
    h = daubechies_scaling_filter_3()
    i = 0
    while i < 8:
        g[i] = h[((8 - i) & 0xffffffffffffffff) - 1]
        g[i + 1] = -h[((8 - i) & 0xffffffffffffffff) - 2]
        i = i + 2
    return g
def daubechies_wavelet_filter_4():
    g = [0.0]*10
    h = daubechies_scaling_filter_4()
    i = 0
    while i < 10:
        g[i] = h[((10 - i) & 0xffffffffffffffff) - 1]
        g[i + 1] = -h[((10 - i) & 0xffffffffffffffff) - 2]
        i = i + 2
    return g
def daubechies_wavelet_filter_5():
    g = [0.0]*12
    h = daubechies_scaling_filter_5()
    i = 0
    while i < 12:
        g[i] = h[((12 - i) & 0xffffffffffffffff) - 1]
        g[i + 1] = -h[((12 - i) & 0xffffffffffffffff) - 2]
        i = i + 2
    return g
def daubechies_wavelet_filter_6():
    g = [0.0]*16
    h = daubechies_scaling_filter_6()
    i = 0
    while i < 16:
        g[i] = h[((16 - i) & 0xffffffffffffffff) - 1]
        g[i + 1] = -h[((16 - i) & 0xffffffffffffffff) - 2]
        i = i + 2
    return g
def daubechies_wavelet_filter_7():
    g = [0.0]*20
    h = daubechies_scaling_filter_7()
    i = 0
    while i < 20:
        g[i] = h[((20 - i) & 0xffffffffffffffff) - 1]
        g[i + 1] = -h[((20 - i) & 0xffffffffffffffff) - 2]
        i = i + 2
    return g

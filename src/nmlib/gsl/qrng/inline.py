"""Translated from qrng/inline.c of the GNU Scientific Library 2.9.
Author: G. Jungman
GNU General Public License, version 3 or later.
"""

def gsl_qrng_get(q, x):
    return q.type_.get(q.state, q.dimension, x)

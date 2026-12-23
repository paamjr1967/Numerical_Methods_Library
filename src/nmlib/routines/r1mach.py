V = (1.1754943508222875e-38, 3.4028234663852886e+38, 5.960464477539063e-08, 1.1920928955078125e-07, 0.30102999566398120)

def r1mach(_I):
    """Return floating point machine dependent constants."""
    return V[_I[0][_I[1]] - 1]

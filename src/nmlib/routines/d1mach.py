V = (2.2250738585072014e-308, 1.7976931348623157e+308, 1.1102230246251565e-16, 2.220446049250313e-16, 0.30102999566398120)

def d1mach(_I):
    """Return floating point machine dependent constants."""
    return V[_I[0][_I[1]] - 1]

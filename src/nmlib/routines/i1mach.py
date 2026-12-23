V = (5, 6, 7, 6, 32, 4, 2, 31, 2147483647, 2, 24, -125, 128, 53, -1021, 1024)

def i1mach(_I):
    """Return integer machine dependent constants."""
    return V[_I[0][_I[1]] - 1]

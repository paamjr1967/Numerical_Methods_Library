from .._rt import _common, _pow, log10, sqrt
from .r1mach import r1mach

C_ML5MCO = _common('ML5MCO', 7)

def macon():
    """Subsidiary to BVSUP"""
    DD = 0.0
    KE = 0
    C_ML5MCO[0] = r1mach(([4], 0))
    C_ML5MCO[1] = sqrt(C_ML5MCO[0])
    DD = -log10(C_ML5MCO[0])
    C_ML5MCO[6] = int(0.5*DD)
    KE = int(0.5 + 0.75*DD)
    C_ML5MCO[2] = _pow(10.0, -(2*KE))
    C_ML5MCO[3] = sqrt(r1mach(([2], 0)))
    C_ML5MCO[4] = 2.0*C_ML5MCO[0]
    C_ML5MCO[5] = 4.0*C_ML5MCO[0]
    return

from .._rt import _common, _pow, log10, sqrt
from .d1mach import d1mach

C_DML5MC = _common('DML5MC', 7)

def dmacon():
    """Subsidiary to DBVSUP"""
    KE = 0
    DD = 0.0
    C_DML5MC[0] = d1mach(([4], 0))
    C_DML5MC[1] = sqrt(C_DML5MC[0])
    DD = -log10(C_DML5MC[0])
    C_DML5MC[6] = int(0.5*DD)
    KE = int(0.5 + 0.75*DD)
    C_DML5MC[2] = _pow(10.0, -(2*KE))
    C_DML5MC[3] = sqrt(d1mach(([2], 0)))
    C_DML5MC[4] = 2.0*C_DML5MC[0]
    C_DML5MC[5] = 4.0*C_DML5MC[0]
    return

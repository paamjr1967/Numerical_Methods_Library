from .._rt import _common, _io
from .i1mach import i1mach
from .mperr import mperr

C_MPCOM = _common('MPCOM', 35)

def mpchk(_I, _J):
    """Subsidiary to DQDOTA and DQDOTI"""
    I = _I[0][_I[1]]
    J = _J[0][_J[1]]
    IB = MX = 0
    C_MPCOM[3] = i1mach(([4], 0))
    if not C_MPCOM[0] > 1:
        _io.write(C_MPCOM[3], "' *** B =', I10, ' ILLEGAL IN CALL TO MPCHK,'/             ' PERHAPS NOT SET BEFORE CALL TO AN MP ROUTINE ***'", [C_MPCOM[0]])
        mperr()
    if not C_MPCOM[1] > 1:
        _io.write(C_MPCOM[3], "' *** T =', I10, ' ILLEGAL IN CALL TO MPCHK,'/             ' PERHAPS NOT SET BEFORE CALL TO AN MP ROUTINE ***'", [C_MPCOM[1]])
        mperr()
    if not C_MPCOM[2] > C_MPCOM[1]:
        _io.write(C_MPCOM[3], "' *** M .LE. T IN CALL TO MPCHK,'/                         ' PERHAPS NOT SET BEFORE CALL TO AN MP ROUTINE ***'", [])
        mperr()
    IB = 4*C_MPCOM[0]*C_MPCOM[0] - 1
    if not (IB > 0 and 2*IB + 1 > 0):
        _io.write(C_MPCOM[3], "' *** B TOO LARGE IN CALL TO MPCHK ***'", [])
        mperr()
    MX = I*C_MPCOM[1] + J
    if C_MPCOM[4] >= MX:
        return
    _io.write(C_MPCOM[3], "' *** MXR TOO SMALL OR NOT SET TO DIM(R) BEFORE CALL',     ' TO AN MP ROUTINE *** ' /                                        ' *** MXR SHOULD BE AT LEAST', I3, '*T +', I4, ' =', I6, '  ***'  / ' *** ACTUALLY MXR =', I10, ', AND T =', I10, '  ***'", [I, J, MX, C_MPCOM[4], C_MPCOM[1]])
    mperr()
    return

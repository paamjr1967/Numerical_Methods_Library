from .._rt import _io, _pad, sqrt
from ..routines.r1mach import r1mach
from ..routines.sbocls import sbocls
from ..routines.sbols import sbols
from ..routines.scopy import scopy
from ..routines.snrm2 import snrm2

D = [-74.0, 14.0, 66.0, -12.0, 3.0, 4.0, 80.0, -69.0, -72.0, 66.0, 8.0, -12.0, 18.0, 21.0, -5.0, -30.0, -7.0, 
    4.0, -11.0, 28.0, 7.0, -23.0, -4.0, 4.0, -4.0, 0.0, 1.0, 3.0, 1.0, 0.0]
BL = [1.0, 0.0, -1.0, 1.0, -4.0, -1.0, 0.0, -3.0, 1.0, -6.0]
BU = [3.0, 2.0, 1.0, 3.0, -2.0, 3.0, 4.0, 1.0, 5.0, -2.0]
XTRUE = [1.0, 2.0, -1.0, 3.0, -4.0, 1.0, 32.0, 30.0, 31.0]
C = [1.0, 10.0, 4.0, 8.0, 1.0, 1.0, 10.0, 2.0, -1.0, 1.0, 1.0, -3.0, -3.0, 2.0, 1.0, 1.0, 5.0, 5.0, 5.0, 1.0, 
    1.0, 4.0, -1.0, -3.0, 1.0]
RHS = [51.0, -61.0, -56.0, 69.0, 10.0, -12.0, -5.0, -9.0, 708.0, 4165.0, -13266.0, 8409.0]

def sbocqx(_LUN, _KPRINT, _IPASS):
    """Quick check for SBOCLS."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    MROWS_ = [0]
    MCON_ = [0]
    RNORM_ = [0.0]
    MODE_ = [0]
    RNORMC_ = [0.0]
    MSG = '    '
    MDW = NCOLS = ITEST = IB = IRHS = J = MPASS = 0
    SR = 0.0
    W = [0.0]*421
    X = [0.0]*330
    RW = [0.0]*355
    BL1 = [0.0]*310
    BU1 = [0.0]*310
    IND = [0]*310
    IW = [0]*320
    IOPT = [0]*340
    MDW = 11
    MROWS_[0] = 6
    NCOLS = 5
    MCON_[0] = 4
    IOPT[0] = 99
    IPASS_[oIPASS] = 1
    ITEST = 0
    if KPRINT >= 2:
        _io.write(LUN, "' TEST   IB IRHS             SR'", [])
    for IB in range(1, 3):
        for IRHS in range(1, 3):
            for J in range(1, NCOLS + 1):
                scopy((MROWS_, 0), (D, J*6-6), ([1], 0), (W, J*11-11), ([1], 0))
            scopy((MROWS_, 0), (RHS, IRHS*6-6), ([1], 0), (W, NCOLS*11), ([1], 0))
            for J in range(1, NCOLS + 1):
                IND[J-1] = 3
            sbols((W, 0), ([MDW], 0), (MROWS_, 0), ([NCOLS], 0), (BL, IB*5-5), (BU, IB*5-5), (IND, 0), (IOPT, 0), (X, 0), (RNORM_, 0), (MODE_, 0), (RW, 0), (IW, 0))
            for J in range(1, NCOLS + 1):
                X[J-1] = X[J-1] - XTRUE[J-1]
            SR = snrm2(([NCOLS], 0), (X, 0), ([1], 0))
            MPASS = 1
            if SR > 10000.0*sqrt(r1mach(([4], 0))):
                MPASS = 0
            IPASS_[oIPASS] = IPASS_[oIPASS]*MPASS
            if KPRINT >= 2:
                MSG = _pad('PASS', 4)
                if MPASS == 0:
                    MSG = _pad('FAIL', 4)
                ITEST = ITEST + 1
                _io.write(LUN, "3I5, 1P, E20.6, ' TEST ', A, 'ED.'", [ITEST, IB, IRHS, SR, MSG])
    for IB in range(1, 3):
        for IRHS in range(1, 3):
            scopy(([11*10], 0), ([0.0], 0), ([0], 0), (W, 0), ([1], 0))
            scopy(([NCOLS], 0), (BL, IB*5-5), ([1], 0), (BL1, 0), ([1], 0))
            scopy(([NCOLS], 0), (BU, IB*5-5), ([1], 0), (BU1, 0), ([1], 0))
            IND[NCOLS] = 2
            IND[NCOLS+1] = 1
            IND[NCOLS+2] = 2
            IND[NCOLS+3] = 3
            BU1[NCOLS] = 5.0
            BL1[NCOLS+1] = 20.0
            BU1[NCOLS+2] = 30.0
            BL1[NCOLS+3] = 11.0
            BU1[NCOLS+3] = 40.0
            for J in range(1, NCOLS + 1):
                scopy((MCON_, 0), (C, J*5-5), ([1], 0), (W, J*11-11), ([1], 0))
                scopy((MROWS_, 0), (D, J*6-6), ([1], 0), (W, MCON_[0]+J*11-11), ([1], 0))
            scopy((MROWS_, 0), (RHS, IRHS*6-6), ([1], 0), (W, MCON_[0]+NCOLS*11), ([1], 0))
            IOPT[0] = 2
            IOPT[1] = 11
            IOPT[2] = 11
            IOPT[3] = 10
            IOPT[4] = 30
            IOPT[5] = 55
            IOPT[6] = 20
            IOPT[7] = 40
            IOPT[8] = 99
            sbocls((W, 0), ([MDW], 0), (MCON_, 0), (MROWS_, 0), ([NCOLS], 0), (BL1, 0), (BU1, 0), (IND, 0), (IOPT, 0), (X, 0), (RNORMC_, 0), (RNORM_, 0), (MODE_, 0), (RW, 0), (IW, 0))
            for J in range(1, NCOLS + MCON_[0] + 1):
                X[J-1] = X[J-1] - XTRUE[J-1]
            SR = snrm2(([NCOLS + MCON_[0]], 0), (X, 0), ([1], 0))
            MPASS = 1
            if SR > 10000.0*sqrt(r1mach(([4], 0))):
                MPASS = 0
            IPASS_[oIPASS] = IPASS_[oIPASS]*MPASS
            if KPRINT >= 2:
                MSG = _pad('PASS', 4)
                if MPASS == 0:
                    MSG = _pad('FAIL', 4)
                ITEST = ITEST + 1
                _io.write(LUN, "3I5, 1P, E20.6, ' TEST ', A, 'ED.'", [ITEST, IB, IRHS, SR, MSG])
    if KPRINT >= 3:
        _io.write(LUN, "(' IPASS VALUE. (A 1 IS GOOD, 0 IS BAD.)',I4)", [IPASS_[oIPASS]])
    if KPRINT >= 2 and IPASS_[oIPASS] == 0:
        _io.write(LUN, "' ERROR IN SBOCLS OR SBOLS'", [])
    return

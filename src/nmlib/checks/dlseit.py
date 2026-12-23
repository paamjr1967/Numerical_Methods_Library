from .._rt import _io, sqrt
from ..routines.d1mach import d1mach
from ..routines.daxpy import daxpy
from ..routines.dcopy import dcopy
from ..routines.ddot import ddot
from ..routines.dlsei import dlsei
from ..routines.dnrm2 import dnrm2
from ..routines.dvout import dvout
from ..routines.numxer import numxer
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

A = [-74.0, 14.0, 66.0, -12.0, 3.0, 4.0, 80.0, -69.0, -72.0, 66.0, 8.0, -12.0, 18.0, 21.0, -5.0, -30.0, -7.0, 
    4.0, -11.0, 28.0, 7.0, -23.0, -4.0, 4.0, -4.0, 0.0, 1.0, 3.0, 1.0, 0.0]
F = [-5.0, -9.0, 708.0, 4165.0, -13266.0, 8409.0]
G = [-1.0, 10.0, -8.0, 8.0, -4.0, -1.0, 10.0, 1.0, -1.0, -2.0, -1.0, -3.0, -2.0, 2.0, 3.0, -1.0, 5.0, -5.0, 
    5.0, -5.0, -1.0, 4.0, 3.0, -3.0, 1.0]
H = [-5.0, 20.0, -40.0, 11.0, -30.0]
SOL = [1.0, 2.0, -1.0, 3.0, -4.0]

def dlseit(_LUN, _KPRINT, _IPASS):
    """Quick check for DLSEI."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    RNORME_ = [0.0]
    RNORML_ = [0.0]
    KONTRL_ = [0]
    MODE_ = [0]
    NERR_ = [0]
    CNORM = RELERR = RELNRM = RESNRM = TNORM = 0.0
    I = IDIGIT = JDIGIT = MA = MDD = ME = MEAP1 = MEP1 = MG = N = NP1 = 0
    FATAL = False
    D = [0.0]*366
    ERR = [0.0]*305
    PRGOPT = [0.0]*304
    WORK = [0.0]*405
    X = [0.0]*305
    IP = [0]*317
    if KPRINT >= 2:
        _io.write(LUN, "'1TEST OF SUBROUTINE DLSEI'", [])
    MDD = 11
    MA = 6
    MG = 5
    N = 5
    ME = 0
    IP[0] = 105
    IP[1] = 17
    NP1 = N + 1
    MEP1 = ME + 1
    MEAP1 = ME + MA + 1
    for I in range(1, N + 1):
        dcopy(([MG], 0), (G, I*5-5), ([1], 0), (D, MEAP1+I*11-12), ([1], 0))
        dcopy(([MA], 0), (A, I*6-6), ([1], 0), (D, MEP1+I*11-12), ([1], 0))
    dcopy(([MG], 0), (H, 0), ([1], 0), (D, MEAP1+NP1*11-12), ([1], 0))
    dcopy(([MA], 0), (F, 0), ([1], 0), (D, MEP1+NP1*11-12), ([1], 0))
    PRGOPT[0] = 1.0
    IDIGIT = -4
    JDIGIT = -11
    for I in range(1, MA + 1):
        WORK[I-1] = ddot(([N], 0), (D, I-1), ([MDD], 0), (SOL, 0), ([1], 0)) - F[I-1]
    RESNRM = dnrm2(([MA], 0), (WORK, 0), ([1], 0))
    dlsei((D, 0), ([MDD], 0), ([ME], 0), ([MA], 0), ([MG], 0), ([N], 0), (PRGOPT, 0), (X, 0), (RNORME_, 0), (RNORML_, 0), (MODE_, 0), (WORK, 0), (IP, 0))
    TNORM = dnrm2(([N], 0), (SOL, 0), ([1], 0))
    dcopy(([N], 0), (SOL, 0), ([1], 0), (ERR, 0), ([1], 0))
    daxpy(([N], 0), ([-1.0], 0), (X, 0), ([1], 0), (ERR, 0), ([1], 0))
    CNORM = dnrm2(([N], 0), (ERR, 0), ([1], 0))
    RELERR = CNORM/TNORM
    RELNRM = (RESNRM - RNORML_[0])/RESNRM
    if RELERR <= 70.0*sqrt(d1mach(([4], 0))) and RELNRM <= 5.0*d1mach(([4], 0)):
        IPASS_[oIPASS] = 1
        if KPRINT >= 3:
            _io.write(LUN, "/' DLSEI PASSED TEST'", [])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "/' DLSEI FAILED TEST'/' RELERR = ',1P,D20.6/' RELNRM = ',         D20.6", [RELERR, RELNRM])
    if KPRINT >= 3:
        dvout(([N], 0), (ERR, 0), (["(' RESIDUALS FROM KNOWN LEAST SQUARES SOLUTION')"], 0), ([IDIGIT], 0))
        dvout(([N], 0), (X, 0), (["(/' SOLUTION COMPUTED BY DLSEI')"], 0), ([JDIGIT], 0))
    if KPRINT >= 2:
        if not (KPRINT == 2 and IPASS_[oIPASS] != 0):
            dvout(([1], 0), ([RESNRM], 0), (["(/' RESIDUAL NORM OF KNOWN LEAST SQUARES SOLUTION')"], 0), ([JDIGIT], 0))
            dvout(([1], 0), (RNORML_, 0), (["(/' RESIDUAL NORM COMPUTED BY DLSEI')"], 0), ([JDIGIT], 0))
            dvout(([1], 0), ([RELERR], 0), (["(/' COMPUTED SOLUTION RELATIVE ERROR')"], 0), ([IDIGIT], 0))
            dvout(([1], 0), ([RELNRM], 0), (["(/' COMPUTED RELATIVE ERROR IN RESIDUAL NORM')"], 0), ([IDIGIT], 0))
    xgetf((KONTRL_, 0))
    if KPRINT <= 2:
        xsetf(([0], 0))
    else:
        xsetf(([1], 0))
    FATAL = False
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "/ ' 2 ERROR MESSAGES EXPECTED'", [])
    dlsei((D, 0), ([0], 0), ([ME], 0), ([MA], 0), ([MG], 0), ([N], 0), (PRGOPT, 0), (X, 0), (RNORME_, 0), (RNORML_, 0), (MODE_, 0), (WORK, 0), (IP, 0))
    if numxer((NERR_, 0)) != 2:
        IPASS_[oIPASS] = 0
        FATAL = True
    xerclr()
    PRGOPT[0] = -1.0
    dlsei((D, 0), ([MDD], 0), ([ME], 0), ([MA], 0), ([MG], 0), ([N], 0), (PRGOPT, 0), (X, 0), (RNORME_, 0), (RNORML_, 0), (MODE_, 0), (WORK, 0), (IP, 0))
    if numxer((NERR_, 0)) != 2:
        IPASS_[oIPASS] = 0
        FATAL = True
    xerclr()
    xsetf((KONTRL_, 0))
    if FATAL:
        if KPRINT >= 2:
            _io.write(LUN, "/ ' AT LEAST ONE INCORRECT ARGUMENT TEST FAILED'", [])
    else:
        if KPRINT >= 3:
            _io.write(LUN, "/ ' ALL INCORRECT ARGUMENT TESTS PASSED'", [])
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "/' ****************DLSEI PASSED ALL TESTS***************'", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' ****************DLSEI FAILED SOME TESTS**************'", [])
    return

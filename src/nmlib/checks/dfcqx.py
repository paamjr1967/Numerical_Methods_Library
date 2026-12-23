from .._rt import _io, sqrt
from ..routines.d1mach import d1mach
from ..routines.dbvalu import dbvalu
from ..routines.dcopy import dcopy
from ..routines.dcv import dcv
from ..routines.dfc import dfc
from ..routines.dmout import dmout
from ..routines.dvout import dvout
from ..routines.ivout import ivout
from ..routines.numxer import numxer
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

LAST = 10
NBKPT = 13
NDATA = 9
NORD = 4
BKPT = [-0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3]
CHECK = [2.095830752e-16, 2.87018885e-05, 0.0002296151081, 0.0007749509897, 0.001836920865, 0.003587736064, 
    0.006199607918, 0.009844747759, 0.01469536692, 0.02092367672, 0.02870188851, 0.03824443882, 
    0.04993466504, 0.06419812979, 0.08146039566, 0.1021470253, 0.1266835812, 0.1554956261, 0.1890087225, 
    0.2276484331, 0.2718403204, 0.321716315, 0.3762338189, 0.434056602, 0.4938484342, 0.5542730855, 
    0.6139943258, 0.671675925, 0.725981653, 0.7755752797, 0.8191205752, 0.8556270903, 0.8854875002, 
    0.9094402609, 0.9282238286, 0.9425766596, 0.9532372098, 0.9609439355, 0.9664352927, 0.9704497377, 
    0.9737257265, 0.9768786393, 0.9800315521, 0.9831844649, 0.9863373777, 0.9894902905, 0.9926011645, 
    0.9954598055, 0.9978139804, 0.9994114563, 1.0]
COEFCK = [1.186380846e-13, -2.826166426e-14, -4.333929094e-15, 0.1722113311, 0.9421965984, 0.9684708719, 
    0.9894902905, 1.005254855, 0.9894902905]
SDDATA = [0.015, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
XDATA = [0.15, 0.27, 0.33, 0.4, 0.43, 0.47, 0.53, 0.58, 0.63]
YDATA = [0.025, 0.05, 0.13, 0.27, 0.37, 0.47, 0.64, 0.77, 0.87]

def dfcqx(_LUN, _KPRINT, _IPASS):
    """Quick check for DFC."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    KONTRL_ = [0]
    II_ = [0]
    MODE_ = [0]
    NERR_ = [0]
    DIFF = ONE = T = TOL = XVAL = ZERO = 0.0
    I = IDIGIT = J = L = N = NCONST = NDEG = NVAL = 0
    FATAL = False
    COEFF = [0.0]*309
    V = [0.0]*555
    W = [0.0]*829
    WORK = [0.0]*312
    XCONST = [0.0]*311
    YCONST = [0.0]*311
    IW = [0]*330
    NDERIV = [0]*311
    if KPRINT >= 2:
        _io.write(LUN, "'1' / ' Test DFC'", [])
    IPASS_[oIPASS] = 1
    dcopy(([NDATA], 0), (SDDATA, 0), ([0], 0), (SDDATA, 0), ([1], 0))
    ZERO = 0.0
    ONE = 1.0
    NDEG = NORD - 1
    NCONST = 0
    T = BKPT[NORD-1]
    NCONST = NCONST + 1
    XCONST[NCONST-1] = T
    YCONST[NCONST-1] = ZERO
    NDERIV[NCONST-1] = 2 + 4*0
    NCONST = NCONST + 1
    XCONST[NCONST-1] = T
    YCONST[NCONST-1] = ZERO
    NDERIV[NCONST-1] = 1 + 4*1
    for I in range(1, 4):
        L = NDEG + I
        T = BKPT[L-1]
        NCONST = NCONST + 1
        XCONST[NCONST-1] = T
        YCONST[NCONST-1] = ZERO
        NDERIV[NCONST-1] = 1 + 4*2
    NCONST = NCONST + 1
    T = BKPT[LAST-1]
    XCONST[NCONST-1] = T
    YCONST[NCONST-1] = ONE
    NDERIV[NCONST-1] = 2 + 4*0
    NCONST = NCONST + 1
    XCONST[NCONST-1] = BKPT[NORD-1]
    YCONST[NCONST-1] = BKPT[LAST-1]
    NDERIV[NCONST-1] = 3 + 4*1
    for I in range(1, 5):
        NCONST = NCONST + 1
        L = LAST - 4 + I
        XCONST[NCONST-1] = BKPT[L-1]
        YCONST[NCONST-1] = ZERO
        NDERIV[NCONST-1] = 0 + 4*2
    IDIGIT = -4
    if KPRINT >= 3:
        dvout(([NBKPT], 0), (BKPT, 0), (["(' ARRAY OF KNOTS.')"], 0), ([IDIGIT], 0))
        dvout(([NDATA], 0), (XDATA, 0), (["(' INDEPENDENT VARIABLE VALUES')"], 0), ([IDIGIT], 0))
        dvout(([NDATA], 0), (YDATA, 0), (["(' DEPENDENT VARIABLE VALUES')"], 0), ([IDIGIT], 0))
        dvout(([NDATA], 0), (SDDATA, 0), (["(' DEPENDENT VARIABLE UNCERTAINTY')"], 0), ([IDIGIT], 0))
        dvout(([NCONST], 0), (XCONST, 0), (["(' INDEPENDENT VARIABLE CONSTRAINT VALUES')"], 0), ([IDIGIT], 0))
        dvout(([NCONST], 0), (YCONST, 0), (["(' CONSTRAINT VALUES')"], 0), ([IDIGIT], 0))
        ivout(([NCONST], 0), (NDERIV, 0), (["(' CONSTRAINT INDICATOR')"], 0), ([IDIGIT], 0))
    IW[0] = 529
    IW[1] = 30
    MODE_[0] = 2
    dfc(([NDATA], 0), (XDATA, 0), (YDATA, 0), (SDDATA, 0), ([NORD], 0), ([NBKPT], 0), (BKPT, 0), ([NCONST], 0), (XCONST, 0), (YCONST, 0), (NDERIV, 0), (MODE_, 0), (COEFF, 0), (W, 0), (IW, 0))
    TOL = max(7.0*sqrt(d1mach(([4], 0))), 1e-08)
    DIFF = 0.0
    for I in range(1, NDATA + 1):
        DIFF = max(DIFF, abs(COEFF[I-1] - COEFCK[I-1]))
    if DIFF <= TOL:
        FATAL = False
        if KPRINT >= 3:
            _io.write(LUN, "/ ' DFC PASSED TEST 1'", [])
    else:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 2:
            _io.write(LUN, "/ ' DFC FAILED TEST 1'", [])
    if FATAL and KPRINT >= 2 or KPRINT >= 3:
        dvout(([NDATA], 0), (COEFCK, 0), (["(/' PREDICTED COEFFICIENTS OF THE B-SPLINE " + "FROM SAMPLE')"], 0), ([IDIGIT], 0))
        dvout(([NDATA], 0), (COEFF, 0), (["(/' COEFFICIENTS OF THE B-SPLINE COMPUTED " + "BY DFC')"], 0), ([IDIGIT], 0))
    N = NBKPT - NORD
    NVAL = 51
    for I in range(1, NVAL + 1):
        XVAL = float(I - 1)/(NVAL - 1)
        II_[0] = 1
        for J in range(1, 4):
            V[I+J*51-1] = dbvalu((BKPT, 0), (COEFF, 0), ([N], 0), ([NORD], 0), ([J - 1], 0), ([XVAL], 0), (II_, 0), (WORK, 0))
        V[I-1] = XVAL
        V[I+203] = sqrt(dcv(([XVAL], 0), ([NDATA], 0), ([NCONST], 0), ([NORD], 0), ([NBKPT], 0), (BKPT, 0), (W, 0)))
    DIFF = 0.0
    for I in range(1, NVAL + 1):
        DIFF = max(DIFF, abs(V[I+50] - CHECK[I-1]))
    if DIFF <= TOL:
        FATAL = False
        if KPRINT >= 3:
            _io.write(LUN, "/ ' DFC (AND DBVALU) PASSED TEST 2'", [])
    else:
        IPASS_[oIPASS] = 0
        FATAL = True
        if KPRINT >= 2:
            _io.write(LUN, "/ ' DFC (AND DBVALU) FAILED TEST 2'", [])
    if FATAL and KPRINT >= 2 or KPRINT >= 3:
        dmout(([NVAL], 0), ([5], 0), ([NVAL], 0), (V, 0), (["(16X, 'X', 10X, 'FNCN', 8X," + "'1ST D', 7X, '2ND D', 7X, 'ERROR')"], 0), ([IDIGIT], 0))
        _io.write(LUN, "/ ' VALUES SHOULD CORRESPOND TO THOSE IN ','SAND78-1291,',        ' P. 26'", [])
    xgetf((KONTRL_, 0))
    if KPRINT <= 2:
        xsetf(([0], 0))
    else:
        xsetf(([1], 0))
    FATAL = False
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "/ ' TRIGGER 6 ERROR MESSAGES',/", [])
    dfc(([NDATA], 0), (XDATA, 0), (YDATA, 0), (SDDATA, 0), ([0], 0), ([NBKPT], 0), (BKPT, 0), ([NCONST], 0), (XCONST, 0), (YCONST, 0), (NDERIV, 0), (MODE_, 0), (COEFF, 0), (W, 0), (IW, 0))
    if numxer((NERR_, 0)) != 2:
        FATAL = True
    xerclr()
    dfc(([NDATA], 0), (XDATA, 0), (YDATA, 0), (SDDATA, 0), ([NORD], 0), ([0], 0), (BKPT, 0), ([NCONST], 0), (XCONST, 0), (YCONST, 0), (NDERIV, 0), (MODE_, 0), (COEFF, 0), (W, 0), (IW, 0))
    if numxer((NERR_, 0)) != 2:
        FATAL = True
    xerclr()
    dfc(([-1], 0), (XDATA, 0), (YDATA, 0), (SDDATA, 0), ([NORD], 0), ([NBKPT], 0), (BKPT, 0), ([NCONST], 0), (XCONST, 0), (YCONST, 0), (NDERIV, 0), (MODE_, 0), (COEFF, 0), (W, 0), (IW, 0))
    if numxer((NERR_, 0)) != 2:
        FATAL = True
    xerclr()
    MODE_[0] = 0
    dfc(([NDATA], 0), (XDATA, 0), (YDATA, 0), (SDDATA, 0), ([NORD], 0), ([NBKPT], 0), (BKPT, 0), ([NCONST], 0), (XCONST, 0), (YCONST, 0), (NDERIV, 0), (MODE_, 0), (COEFF, 0), (W, 0), (IW, 0))
    if numxer((NERR_, 0)) != 2:
        FATAL = True
    xerclr()
    IW[0] = 10
    dfc(([NDATA], 0), (XDATA, 0), (YDATA, 0), (SDDATA, 0), ([NORD], 0), ([NBKPT], 0), (BKPT, 0), ([NCONST], 0), (XCONST, 0), (YCONST, 0), (NDERIV, 0), (MODE_, 0), (COEFF, 0), (W, 0), (IW, 0))
    if numxer((NERR_, 0)) != 2:
        FATAL = True
    xerclr()
    IW[0] = 529
    IW[1] = 2
    dfc(([NDATA], 0), (XDATA, 0), (YDATA, 0), (SDDATA, 0), ([NORD], 0), ([NBKPT], 0), (BKPT, 0), ([NCONST], 0), (XCONST, 0), (YCONST, 0), (NDERIV, 0), (MODE_, 0), (COEFF, 0), (W, 0), (IW, 0))
    if numxer((NERR_, 0)) != 2:
        FATAL = True
    xerclr()
    xsetf((KONTRL_, 0))
    if FATAL:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "' AT LEAST ONE INCORRECT ARGUMENT TEST FAILED'", [])
    else:
        if KPRINT >= 3:
            _io.write(LUN, "' ALL INCORRECT ARGUMENT TESTS PASSED'", [])
    if IPASS_[oIPASS] == 1 and KPRINT >= 2:
        _io.write(LUN, "/' ****************DFC PASSED ALL TESTS*****************'", [])
    if IPASS_[oIPASS] == 0 and KPRINT >= 1:
        _io.write(LUN, "/' ***************DFC FAILED SOME TESTS*****************'", [])
    return

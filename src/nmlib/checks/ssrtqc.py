from .._rt import _io
from ..routines.numxer import numxer
from ..routines.spperm import spperm
from ..routines.spsort import spsort
from ..routines.ssort import ssort
from ..routines.xerclr import xerclr
from ..routines.xsetf import xsetf

X = [36.0, 54.0, -1.0, 29.0, 1.0, 80.0, 98.0, 99.0, 55.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, -9.0, 
    -8.0, -7.0, -6.0, -5.0, -4.0, -3.0, -2.0, -1.0, 36.0, 54.0, -1.0, 29.0, 1.0, 80.0, 98.0, 99.0, 55.0]
XS = [-1.0, 1.0, 29.0, 36.0, 54.0, 55.0, 80.0, 98.0, 99.0, 9.0, 8.0, 7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 1.0, -1.0, 
    -2.0, -3.0, -4.0, -5.0, -6.0, -7.0, -8.0, -9.0, -1.0, 1.0, 29.0, 36.0, 54.0, 55.0, 80.0, 98.0, 99.0]
IX = [3, 5, 4, 1, 2, 9, 6, 7, 8, 9, 8, 7, 6, 5, 4, 3, 2, 1, 9, 8, 7, 6, 5, 4, 3, 2, 1, 3, 5, 4, 1, 2, 9, 6, 7, 
    8]
KFLAG = [2, -1, -2, 1]

def ssrtqc(_LUN, _KPRINT, _IPASS):
    """Quick check for SLATEC routines SSORT, SPSORT, SPPERM"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IER_ = [0]
    NERR_ = [0]
    FAIL = False
    J = I = KABS = NN = KKFLAG = 0
    Y = [0.0]*309
    YC = [0.0]*309
    IY = [0]*309
    if KPRINT >= 2:
        _io.write(LUN, '/ 1X,A,I2', ['================='])
        _io.write(LUN, '1X,A,I2', ['OUTPUT FROM SSRTQC'])
        _io.write(LUN, '1X,A,I2', ['================='])
    IPASS_[oIPASS] = 1
    for J in range(1, 5):
        for I in range(1, 10):
            Y[I-1] = X[I+J*9-10]
            YC[I-1] = X[I+J*9-10]
        ssort((Y, 0), (YC, 0), ([9], 0), (KFLAG, J-1))
        KABS = abs(KFLAG[J-1])
        FAIL = False
        for I in range(1, 10):
            FAIL = FAIL or Y[I-1] != XS[I+J*9-10] or KABS == 1 and YC[I-1] != X[I+J*9-10] or KABS == 2 and YC[I-1] != XS[I+J*9-10]
        if FAIL:
            IPASS_[oIPASS] = 0
            if KPRINT > 0:
                _io.write(LUN, '/ 1X,A,I2', ['SSORT FAILED TEST ', J])
        else:
            if KPRINT >= 2:
                _io.write(LUN, '/ 1X,A,I2', ['SSORT PASSED TEST ', J])
        if FAIL and KPRINT >= 2 or KPRINT >= 3:
            _io.write(LUN, '/ 1X,A,I2', ['------------------------'])
            _io.write(LUN, '1X,A,I2', ['DETAILS OF SSORT TEST ', J])
            _io.write(LUN, '1X,A,I2', ['------------------------'])
            _io.write(LUN, '1X,A,I2', ['1ST ARGUMENT (VECTOR TO BE SORTED)'])
            _io.write(LUN, '1X,A,9F4.0', ['             INPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [X[I_i+J*9-10]]]])
            _io.write(LUN, '1X,A,9F4.0', ['   COMPUTED OUTPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [Y[I_i-1]]]])
            _io.write(LUN, '1X,A,9F4.0', ['    CORRECT OUTPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [XS[I_i+J*9-10]]]])
            _io.write(LUN, '1X,A,I2', ['2ND ARGUMENT (VECTOR CARRIED ALONG)'])
            _io.write(LUN, '1X,A,9F4.0', ['             INPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [X[I_i+J*9-10]]]])
            _io.write(LUN, '1X,A,9F4.0', ['   COMPUTED OUTPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [YC[I_i-1]]]])
            if KABS == 1:
                _io.write(LUN, '1X,A,9F4.0', ['    CORRECT OUTPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [X[I_i+J*9-10]]]])
            else:
                _io.write(LUN, '1X,A,9F4.0', ['    CORRECT OUTPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [XS[I_i+J*9-10]]]])
            _io.write(LUN, '1X,A,I2', ['3RD ARGUMENT (VECTOR LENGTH)'])
            _io.write(LUN, '1X,A,9I4', ['             INPUT = ', 9])
            _io.write(LUN, '1X,A,I2', ['4TH ARGUMENT (TYPE OF SORT)'])
            _io.write(LUN, '1X,A,9I4', ['             INPUT = ', KFLAG[J-1]])
    for J in range(1, 5):
        for I in range(1, 10):
            Y[I-1] = X[I+J*9-10]
        spsort((Y, 0), ([9], 0), (IY, 0), (KFLAG, J-1), (IER_, 0))
        KABS = abs(KFLAG[J-1])
        FAIL = False or IER_[0] > 0
        for I in range(1, 10):
            FAIL = FAIL or IY[I-1] != IX[I+J*9-10] or KABS == 1 and Y[I-1] != X[I+J*9-10] or KABS == 2 and Y[I-1] != XS[I+J*9-10]
        if FAIL:
            IPASS_[oIPASS] = 0
            if KPRINT > 0:
                _io.write(LUN, '/ 1X,A,I2', ['SPSORT FAILED TEST ', J])
        else:
            if KPRINT >= 2:
                _io.write(LUN, '/ 1X,A,I2', ['SPSORT PASSED TEST ', J])
        if FAIL and KPRINT >= 2 or KPRINT >= 3:
            _io.write(LUN, '/ 1X,A,I2', ['-------------------------'])
            _io.write(LUN, '1X,A,I2', ['DETAILS OF SPSORT TEST ', J])
            _io.write(LUN, '1X,A,I2', ['-------------------------'])
            _io.write(LUN, '1X,A,I2', ['1ST ARGUMENT (VECTOR TO BE SORTED)'])
            _io.write(LUN, '1X,A,9F4.0', ['             INPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [X[I_i+J*9-10]]]])
            _io.write(LUN, '1X,A,9F4.0', ['   COMPUTED OUTPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [Y[I_i-1]]]])
            if KABS == 1:
                _io.write(LUN, '1X,A,9F4.0', ['    CORRECT OUTPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [X[I_i+J*9-10]]]])
            else:
                _io.write(LUN, '1X,A,9F4.0', ['    CORRECT OUTPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [XS[I_i+J*9-10]]]])
            _io.write(LUN, '1X,A,I2', ['2ND ARGUMENT (VECTOR LENGTH)'])
            _io.write(LUN, '1X,A,9I4', ['             INPUT = ', 9])
            _io.write(LUN, '1X,A,I2', ['3RD ARGUMENT (PERMUTATION VECTOR)'])
            _io.write(LUN, '1X,A,9I4', ['   COMPUTED OUTPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [IY[I_i-1]]]])
            _io.write(LUN, '1X,A,9I4', ['    CORRECT OUTPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [IX[I_i+J*9-10]]]])
            _io.write(LUN, '1X,A,I2', ['4TH ARGUMENT (TYPE OF SORT)'])
            _io.write(LUN, '1X,A,9I4', ['             INPUT = ', KFLAG[J-1]])
    if KPRINT <= 2:
        xsetf(([0], 0))
    else:
        xsetf(([-1], 0))
    NN = -1
    KKFLAG = 1
    if KPRINT >= 3:
        _io.write(LUN, '*', [])
    xerclr()
    spsort((Y, 0), ([NN], 0), (IY, 0), ([KKFLAG], 0), (IER_, 0))
    if numxer((NERR_, 0)) != IER_[0]:
        IPASS_[oIPASS] = 0
    NN = 1
    KKFLAG = 0
    if KPRINT >= 3:
        _io.write(LUN, '*', [])
    xerclr()
    spsort((Y, 0), ([NN], 0), (IY, 0), ([KKFLAG], 0), (IER_, 0))
    if numxer((NERR_, 0)) != IER_[0]:
        IPASS_[oIPASS] = 0
    if KPRINT >= 2 and IPASS_[oIPASS] == 1:
        _io.write(LUN, '*', [])
        _io.write(LUN, '*', [' SPSORT PASSED ERROR MESSAGE TESTS'])
    elif KPRINT >= 1 and IPASS_[oIPASS] == 0:
        _io.write(LUN, '*', [])
        _io.write(LUN, '*', [' SPSORT FAILED ERROR MESSAGE TESTS'])
    for J in range(1, 5):
        KABS = abs(KFLAG[J-1])
        for I in range(1, 10):
            Y[I-1] = X[I+J*9-10]
            if KABS == 1:
                IY[I-1] = I
            else:
                IY[I-1] = IX[I+J*9-10]
        spperm((Y, 0), ([9], 0), (IY, 0), (IER_, 0))
        FAIL = False or IER_[0] > 0
        for I in range(1, 10):
            FAIL = FAIL or KABS == 1 and IY[I-1] != I or KABS == 2 and IY[I-1] != IX[I+J*9-10] or KABS == 1 and Y[I-1] != X[I+J*9-10] or KABS == 2 and Y[I-1] != XS[I+J*9-10]
        if FAIL:
            IPASS_[oIPASS] = 0
            if KPRINT > 0:
                _io.write(LUN, '/ 1X,A,I2', ['SPPERM FAILED TEST ', J])
        else:
            if KPRINT >= 2:
                _io.write(LUN, '/ 1X,A,I2', ['SPPERM PASSED TEST ', J])
        if FAIL and KPRINT >= 2 or KPRINT >= 3:
            _io.write(LUN, '/ 1X,A,I2', ['------------------------'])
            _io.write(LUN, '1X,A,I2', ['DETAILS OF SPPERM TEST', J])
            _io.write(LUN, '1X,A,I2', ['------------------------'])
            _io.write(LUN, '1X,A,I2', ['1ST ARGUMENT (VECTOR TO BE PERMUTED)'])
            _io.write(LUN, '1X,A,9F4.0', ['             INPUT =', *[_x for I_i in range(1, 9 + 1) for _x in [X[I_i+J*9-10]]]])
            _io.write(LUN, '1X,A,9F4.0', ['   COMPUTED OUTPUT =', *[_x for I_i in range(1, 9 + 1) for _x in [Y[I_i-1]]]])
            if KABS == 1:
                _io.write(LUN, '1X,A,9F4.0', ['    CORRECT OUTPUT =', *[_x for I_i in range(1, 9 + 1) for _x in [X[I_i+J*9-10]]]])
            else:
                _io.write(LUN, '1X,A,9F4.0', ['    CORRECT OUTPUT =', *[_x for I_i in range(1, 9 + 1) for _x in [XS[I_i+J*9-10]]]])
            _io.write(LUN, '1X,A,I2', ['2ND ARGUMENT (VECTOR LENGTH)'])
            _io.write(LUN, '1X,A,9I4', ['             INPUT =', 9])
            _io.write(LUN, '1X,A,I2', ['3RD ARGUMENT (PERMUTATION VECTOR)'])
            _io.write(LUN, '1X,A,9I4', ['             INPUT =', *[_x for I_i in range(1, 9 + 1) for _x in [IY[I_i-1]]]])
            _io.write(LUN, '1X,A,I2', ['4TH ARGUMENT (ERROR FLAG)'])
            _io.write(LUN, '1X,A,9I4', ['             OUTPUT =', IER_[0]])
    if KPRINT <= 2:
        xsetf(([0], 0))
    else:
        xsetf(([-1], 0))
    NN = -1
    if KPRINT >= 3:
        _io.write(LUN, '*', [])
    xerclr()
    spperm((Y, 0), ([NN], 0), (IY, 0), (IER_, 0))
    if numxer((NERR_, 0)) != IER_[0]:
        IPASS_[oIPASS] = 0
    NN = 1
    IY[0] = 5
    if KPRINT >= 3:
        _io.write(LUN, '*', [])
    xerclr()
    spperm((Y, 0), ([NN], 0), (IY, 0), (IER_, 0))
    if numxer((NERR_, 0)) != IER_[0]:
        IPASS_[oIPASS] = 0
    if KPRINT >= 2 and IPASS_[oIPASS] == 1:
        _io.write(LUN, '*', [])
        _io.write(LUN, '*', [' SPPERM PASSED ERROR MESSAGE TESTS'])
    elif KPRINT >= 1 and IPASS_[oIPASS] == 0:
        _io.write(LUN, '*', [])
        _io.write(LUN, '*', [' SPPERM FAILED ERROR MESSAGE TESTS'])
    return

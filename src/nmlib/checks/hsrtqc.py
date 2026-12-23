from .._rt import _io, _pad, _scmp
from ..routines.hpperm import hpperm
from ..routines.hpsort import hpsort
from ..routines.numxer import numxer
from ..routines.xerclr import xerclr
from ..routines.xsetf import xsetf

X = ['AC', 'AZ', 'AD', 'AA', 'AB', 'ZZ', 'ZA', 'ZX', 'ZY', 'AA', 'BB', 'CC', 'DD', 'EE', 'FF', 'GG', 'HH', 
    'II', 'AA', 'BB', 'CC', 'DD', 'EE', 'FF', 'GG', 'HH', 'II', 'AC', 'AZ', 'AD', 'AA', 'AB', 'ZZ', 'ZA', 
    'ZX', 'ZY']
XS = ['AA', 'AB', 'AC', 'AD', 'AZ', 'ZA', 'ZX', 'ZY', 'ZZ', 'II', 'HH', 'GG', 'FF', 'EE', 'DD', 'CC', 'BB', 
    'AA', 'II', 'HH', 'GG', 'FF', 'EE', 'DD', 'CC', 'BB', 'AA', 'AA', 'AB', 'AC', 'AD', 'AZ', 'ZA', 'ZX', 
    'ZY', 'ZZ']
IX = [4, 5, 1, 3, 2, 7, 8, 9, 6, 9, 8, 7, 6, 5, 4, 3, 2, 1, 9, 8, 7, 6, 5, 4, 3, 2, 1, 4, 5, 1, 3, 2, 7, 8, 9, 
    6]
KFLAG = [2, -1, -2, 1]

def hsrtqc(_LUN, _KPRINT, _IPASS):
    """Quick check for SLATEC routine HPSORT, HPPERM"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    SHORT_ = [' ']
    IER_ = [0]
    NERR_ = [0]
    FAIL = False
    J = I = KABS = NN = KKFLAG = STRBEG = STREND = 0
    Y = ['  ']*309
    WORK = ['  ']*309
    IY = [0]*309
    if KPRINT >= 2:
        _io.write(LUN, '/ 1X,A,I2', ['================='])
        _io.write(LUN, '1X,A,I2', ['OUTPUT FROM HSRTQC'])
        _io.write(LUN, '1X,A,I2', ['================='])
    IPASS_[oIPASS] = 1
    for J in range(1, 5):
        for I in range(1, 10):
            Y[I-1] = _pad(X[I+J*9-10], 2)
        hpsort((Y, 0), ([9], 0), ([1], 0), ([2], 0), (IY, 0), (KFLAG, J-1), (WORK, 0), (IER_, 0))
        KABS = abs(KFLAG[J-1])
        FAIL = False or IER_[0] > 0
        for I in range(1, 10):
            FAIL = FAIL or IY[I-1] != IX[I+J*9-10] or KABS == 1 and _scmp(Y[I-1], X[I+J*9-10]) != 0 or KABS == 2 and _scmp(Y[I-1], XS[I+J*9-10]) != 0
        if FAIL:
            IPASS_[oIPASS] = 0
            if KPRINT > 0:
                _io.write(LUN, '/ 1X,A,I2', ['HPSORT FAILED TEST ', J])
        else:
            if KPRINT >= 2:
                _io.write(LUN, '/ 1X,A,I2', ['HPSORT PASSED TEST ', J])
        if FAIL and KPRINT >= 2 or KPRINT >= 3:
            _io.write(LUN, '/ 1X,A,I2', ['-------------------------'])
            _io.write(LUN, '1X,A,I2', ['DETAILS OF HPSORT TEST ', J])
            _io.write(LUN, '1X,A,I2', ['-------------------------'])
            _io.write(LUN, '1X,A,I2', ['1ST ARGUMENT (VECTOR TO BE SORTED)'])
            _io.write(LUN, '1X,A,9(2X,A2)', ['             INPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [X[I_i+J*9-10]]]])
            _io.write(LUN, '1X,A,9(2X,A2)', ['   COMPUTED OUTPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [Y[I_i-1]]]])
            if KABS == 1:
                _io.write(LUN, '1X,A,9(2X,A2)', ['    CORRECT OUTPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [X[I_i+J*9-10]]]])
            else:
                _io.write(LUN, '1X,A,9(2X,A2)', ['    CORRECT OUTPUT = ', *[_x for I_i in range(1, 9 + 1) for _x in [XS[I_i+J*9-10]]]])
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
    STRBEG = 1
    STREND = 2
    KKFLAG = 1
    if KPRINT >= 3:
        _io.write(LUN, '*', [])
    xerclr()
    hpsort((Y, 0), ([NN], 0), ([STRBEG], 0), ([STREND], 0), (IY, 0), ([KKFLAG], 0), (WORK, 0), (IER_, 0))
    if numxer((NERR_, 0)) != IER_[0]:
        IPASS_[oIPASS] = 0
    NN = 1
    STRBEG = 1
    STREND = 2
    KKFLAG = 0
    if KPRINT >= 3:
        _io.write(LUN, '*', [])
    xerclr()
    hpsort((Y, 0), ([NN], 0), ([STRBEG], 0), ([STREND], 0), (IY, 0), ([KKFLAG], 0), (WORK, 0), (IER_, 0))
    if numxer((NERR_, 0)) != IER_[0]:
        IPASS_[oIPASS] = 0
    NN = 1
    STRBEG = 1
    STREND = 2
    KKFLAG = 1
    if KPRINT >= 3:
        _io.write(LUN, '*', [])
    xerclr()
    hpsort((Y, 0), ([NN], 0), ([STRBEG], 0), ([STREND], 0), (IY, 0), ([KKFLAG], 0), (SHORT_, 0), (IER_, 0))
    if numxer((NERR_, 0)) != IER_[0]:
        IPASS_[oIPASS] = 0
    NN = 1
    STRBEG = 2
    STREND = 1
    KKFLAG = 1
    if KPRINT >= 3:
        _io.write(LUN, '*', [])
    xerclr()
    hpsort((Y, 0), ([NN], 0), ([STRBEG], 0), ([STREND], 0), (IY, 0), ([KKFLAG], 0), (WORK, 0), (IER_, 0))
    if numxer((NERR_, 0)) != IER_[0]:
        IPASS_[oIPASS] = 0
    NN = 1
    STRBEG = -1
    STREND = 2
    KKFLAG = 1
    if KPRINT >= 3:
        _io.write(LUN, '*', [])
    xerclr()
    hpsort((Y, 0), ([NN], 0), ([STRBEG], 0), ([STREND], 0), (IY, 0), ([KKFLAG], 0), (WORK, 0), (IER_, 0))
    if numxer((NERR_, 0)) != IER_[0]:
        IPASS_[oIPASS] = 0
    NN = 1
    STRBEG = 1
    STREND = 3
    KKFLAG = 1
    if KPRINT >= 3:
        _io.write(LUN, '*', [])
    xerclr()
    hpsort((Y, 0), ([NN], 0), ([STRBEG], 0), ([STREND], 0), (IY, 0), ([KKFLAG], 0), (WORK, 0), (IER_, 0))
    if numxer((NERR_, 0)) != IER_[0]:
        IPASS_[oIPASS] = 0
    if KPRINT >= 2 and IPASS_[oIPASS] == 1:
        _io.write(LUN, '*', [])
        _io.write(LUN, '*', [' HPSORT PASSED ERROR MESSAGE TESTS'])
    elif KPRINT >= 1 and IPASS_[oIPASS] == 0:
        _io.write(LUN, '*', [])
        _io.write(LUN, '*', [' HPSORT FAILED ERROR MESSAGE TESTS'])
    for J in range(1, 5):
        KABS = abs(KFLAG[J-1])
        for I in range(1, 10):
            Y[I-1] = _pad(X[I+J*9-10], 2)
            if KABS == 1:
                IY[I-1] = I
            else:
                IY[I-1] = IX[I+J*9-10]
        hpperm((Y, 0), ([9], 0), (IY, 0), (WORK, 0), (IER_, 0))
        FAIL = False or IER_[0] > 0
        for I in range(1, 10):
            FAIL = FAIL or KABS == 1 and IY[I-1] != I or KABS == 2 and IY[I-1] != IX[I+J*9-10] or KABS == 1 and _scmp(Y[I-1], X[I+J*9-10]) != 0 or KABS == 2 and _scmp(Y[I-1], XS[I+J*9-10]) != 0
        if FAIL:
            IPASS_[oIPASS] = 0
            if KPRINT > 0:
                _io.write(LUN, '/ 1X,A,I2', ['HPPERM FAILED TEST ', J])
        else:
            if KPRINT >= 2:
                _io.write(LUN, '/ 1X,A,I2', ['HPPERM PASSED TEST ', J])
        if FAIL and KPRINT >= 2 or KPRINT >= 3:
            _io.write(LUN, '/ 1X,A,I2', ['------------------------'])
            _io.write(LUN, '1X,A,I2', ['DETAILS OF HPPERM TEST', J])
            _io.write(LUN, '1X,A,I2', ['------------------------'])
            _io.write(LUN, '1X,A,I2', ['1ST ARGUMENT (VECTOR TO BE PERMUTED)'])
            _io.write(LUN, '1X,A,9(2X,A2)', ['             INPUT =', *[_x for I_i in range(1, 9 + 1) for _x in [X[I_i+J*9-10]]]])
            _io.write(LUN, '1X,A,9(2X,A2)', ['   COMPUTED OUTPUT =', *[_x for I_i in range(1, 9 + 1) for _x in [Y[I_i-1]]]])
            if KABS == 1:
                _io.write(LUN, '1X,A,9(2X,A2)', ['    CORRECT OUTPUT =', *[_x for I_i in range(1, 9 + 1) for _x in [X[I_i+J*9-10]]]])
            else:
                _io.write(LUN, '1X,A,9(2X,A2)', ['    CORRECT OUTPUT =', *[_x for I_i in range(1, 9 + 1) for _x in [XS[I_i+J*9-10]]]])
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
    hpperm((Y, 0), ([NN], 0), (IY, 0), (WORK, 0), (IER_, 0))
    if numxer((NERR_, 0)) != IER_[0]:
        IPASS_[oIPASS] = 0
    NN = 1
    IY[0] = 5
    if KPRINT >= 3:
        _io.write(LUN, '*', [])
    xerclr()
    hpperm((Y, 0), ([NN], 0), (IY, 0), (WORK, 0), (IER_, 0))
    if numxer((NERR_, 0)) != IER_[0]:
        IPASS_[oIPASS] = 0
    if KPRINT >= 2 and IPASS_[oIPASS] == 1:
        _io.write(LUN, '*', [])
        _io.write(LUN, '*', [' HPPERM PASSED ERROR MESSAGE TESTS'])
    elif KPRINT >= 1 and IPASS_[oIPASS] == 0:
        _io.write(LUN, '*', [])
        _io.write(LUN, '*', [' HPPERM FAILED ERROR MESSAGE TESTS'])
    return

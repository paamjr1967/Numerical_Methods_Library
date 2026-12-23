from .._rt import _io
from .chkxer import chkxer
from ..routines.dgbmv import dgbmv
from ..routines.dgemv import dgemv
from ..routines.dger import dger
from ..routines.dsbmv import dsbmv
from ..routines.dspmv import dspmv
from ..routines.dspr import dspr
from ..routines.dspr2 import dspr2
from ..routines.dsymv import dsymv
from ..routines.dsyr import dsyr
from ..routines.dsyr2 import dsyr2
from ..routines.dtbmv import dtbmv
from ..routines.dtbsv import dtbsv
from ..routines.dtpmv import dtpmv
from ..routines.dtpsv import dtpsv
from ..routines.dtrmv import dtrmv
from ..routines.dtrsv import dtrsv
from ..routines.xerclr import xerclr
from ..routines.xerdmp import xerdmp
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def dchke2(_ISNUM, _SRNAMT, _NOUT, _KPRINT, _FATAL):
    """Test the error exits from the Level 2 Blas."""
    ISNUM = _ISNUM[0][_ISNUM[1]]
    SRNAMT = _SRNAMT[0][_SRNAMT[1]]
    NOUT = _NOUT[0][_NOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    FATAL_, oFATAL = _FATAL
    KONTRL_ = [0]
    INFOT = 0
    ALPHA = BETA = 0.0
    A = [0.0]*301
    X = [0.0]*301
    Y = [0.0]*301
    _p1 = 0
    while True:
        if _p1 == 0:
            xgetf((KONTRL_, 0))
            if KPRINT <= 2:
                xsetf(([0], 0))
            else:
                xsetf(([1], 0))
            _t2 = ISNUM
            if _t2 == 1:
                _p1 = 10
                continue
            if _t2 == 2:
                _p1 = 20
                continue
            if _t2 == 3:
                _p1 = 30
                continue
            if _t2 == 4:
                _p1 = 40
                continue
            if _t2 == 5:
                _p1 = 50
                continue
            if _t2 == 6:
                _p1 = 60
                continue
            if _t2 == 7:
                _p1 = 70
                continue
            if _t2 == 8:
                _p1 = 80
                continue
            if _t2 == 9:
                _p1 = 90
                continue
            if _t2 == 10:
                _p1 = 100
                continue
            if _t2 == 11:
                _p1 = 110
                continue
            if _t2 == 12:
                _p1 = 120
                continue
            if _t2 == 13:
                _p1 = 130
                continue
            if _t2 == 14:
                _p1 = 140
                continue
            if _t2 == 15:
                _p1 = 150
                continue
            if _t2 == 16:
                _p1 = 160
                continue
            _p1 = 10
        if _p1 == 10:
            INFOT = 1
            xerclr()
            dgemv((['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dgemv((['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dgemv((['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dgemv((['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            dgemv((['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dgemv((['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 20:
            INFOT = 1
            xerclr()
            dgbmv((['/'], 0), ([0], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dgbmv((['N'], 0), ([-1], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dgbmv((['N'], 0), ([0], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dgbmv((['N'], 0), ([0], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dgbmv((['N'], 0), ([2], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            dgbmv((['N'], 0), ([0], 0), ([0], 0), ([1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            dgbmv((['N'], 0), ([0], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            dgbmv((['N'], 0), ([0], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 30:
            INFOT = 1
            xerclr()
            dsymv((['/'], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dsymv((['U'], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dsymv((['U'], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsymv((['U'], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            dsymv((['U'], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 40:
            INFOT = 1
            xerclr()
            dsbmv((['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dsbmv((['U'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dsbmv((['U'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dsbmv((['U'], 0), ([0], 0), ([1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            dsbmv((['U'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dsbmv((['U'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 50:
            INFOT = 1
            xerclr()
            dspmv((['/'], 0), ([0], 0), ([ALPHA], 0), (A, 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dspmv((['U'], 0), ([-1], 0), ([ALPHA], 0), (A, 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dspmv((['U'], 0), ([0], 0), ([ALPHA], 0), (A, 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dspmv((['U'], 0), ([0], 0), ([ALPHA], 0), (A, 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 60:
            INFOT = 1
            xerclr()
            dtrmv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dtrmv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dtrmv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dtrmv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrmv((['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            dtrmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 70:
            INFOT = 1
            xerclr()
            dtbmv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dtbmv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dtbmv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dtbmv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtbmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dtbmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtbmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 80:
            INFOT = 1
            xerclr()
            dtpmv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dtpmv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dtpmv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dtpmv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dtpmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 90:
            INFOT = 1
            xerclr()
            dtrsv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dtrsv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dtrsv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dtrsv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrsv((['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            dtrsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 100:
            INFOT = 1
            xerclr()
            dtbsv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dtbsv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dtbsv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dtbsv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtbsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dtbsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtbsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 110:
            INFOT = 1
            xerclr()
            dtpsv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dtpsv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dtpsv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dtpsv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dtpsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 120:
            INFOT = 1
            xerclr()
            dger(([-1], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dger(([0], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dger(([0], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dger(([0], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([0], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dger(([2], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 130:
            INFOT = 1
            xerclr()
            dsyr((['/'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dsyr((['U'], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dsyr((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsyr((['U'], 0), ([2], 0), ([ALPHA], 0), (X, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 140:
            INFOT = 1
            xerclr()
            dspr((['/'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dspr((['U'], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dspr((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 150:
            INFOT = 1
            xerclr()
            dsyr2((['/'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dsyr2((['U'], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dsyr2((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsyr2((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([0], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dsyr2((['U'], 0), ([2], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 160:
            INFOT = 1
            xerclr()
            dspr2((['/'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dspr2((['U'], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dspr2((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (Y, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dspr2((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([0], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
        if _p1 == 170:
            if KPRINT >= 2:
                xerdmp()
                if not FATAL_[oFATAL]:
                    _io.write(NOUT, "' ', A6, ' PASSED THE TESTS OF ERROR-EXITS'", [SRNAMT])
                else:
                    _io.write(NOUT, "' ******* ', A6, ' FAILED THE TESTS OF ERROR-EXITS *****',      '**'", [SRNAMT])
            xsetf((KONTRL_, 0))
            return
        break

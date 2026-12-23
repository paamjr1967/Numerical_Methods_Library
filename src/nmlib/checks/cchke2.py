from .._rt import _io
from ..routines.cgbmv import cgbmv
from ..routines.cgemv import cgemv
from ..routines.cgerc import cgerc
from ..routines.cgeru import cgeru
from ..routines.chbmv import chbmv
from ..routines.chemv import chemv
from ..routines.cher import cher
from ..routines.cher2 import cher2
from .chkxer import chkxer
from ..routines.chpmv import chpmv
from ..routines.chpr import chpr
from ..routines.chpr2 import chpr2
from ..routines.ctbmv import ctbmv
from ..routines.ctbsv import ctbsv
from ..routines.ctpmv import ctpmv
from ..routines.ctpsv import ctpsv
from ..routines.ctrmv import ctrmv
from ..routines.ctrsv import ctrsv
from ..routines.xerclr import xerclr
from ..routines.xerdmp import xerdmp
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def cchke2(_ISNUM, _SRNAMT, _NOUT, _KPRINT, _FATAL):
    """Test the error exits from the Level 2 Blas."""
    ISNUM = _ISNUM[0][_ISNUM[1]]
    SRNAMT = _SRNAMT[0][_SRNAMT[1]]
    NOUT = _NOUT[0][_NOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    FATAL_, oFATAL = _FATAL
    KONTRL_ = [0]
    INFOT = 0
    ALPHA = BETA = complex(0.0, 0.0)
    RALPHA = 0.0
    A = [complex(0.0, 0.0)]*301
    X = [complex(0.0, 0.0)]*301
    Y = [complex(0.0, 0.0)]*301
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
            if _t2 == 17:
                _p1 = 170
                continue
            _p1 = 10
        if _p1 == 10:
            INFOT = 1
            xerclr()
            cgemv((['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            cgemv((['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cgemv((['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            cgemv((['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            cgemv((['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            cgemv((['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 20:
            INFOT = 1
            xerclr()
            cgbmv((['/'], 0), ([0], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            cgbmv((['N'], 0), ([-1], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cgbmv((['N'], 0), ([0], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cgbmv((['N'], 0), ([0], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cgbmv((['N'], 0), ([2], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            cgbmv((['N'], 0), ([0], 0), ([0], 0), ([1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cgbmv((['N'], 0), ([0], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            cgbmv((['N'], 0), ([0], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 30:
            INFOT = 1
            xerclr()
            chemv((['/'], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            chemv((['U'], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            chemv((['U'], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            chemv((['U'], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            chemv((['U'], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 40:
            INFOT = 1
            xerclr()
            chbmv((['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            chbmv((['U'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            chbmv((['U'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            chbmv((['U'], 0), ([0], 0), ([1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            chbmv((['U'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            chbmv((['U'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 50:
            INFOT = 1
            xerclr()
            chpmv((['/'], 0), ([0], 0), ([ALPHA], 0), (A, 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            chpmv((['U'], 0), ([-1], 0), ([ALPHA], 0), (A, 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            chpmv((['U'], 0), ([0], 0), ([ALPHA], 0), (A, 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            chpmv((['U'], 0), ([0], 0), ([ALPHA], 0), (A, 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 60:
            INFOT = 1
            xerclr()
            ctrmv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ctrmv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ctrmv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ctrmv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrmv((['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            ctrmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 70:
            INFOT = 1
            xerclr()
            ctbmv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ctbmv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ctbmv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ctbmv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctbmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ctbmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctbmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 80:
            INFOT = 1
            xerclr()
            ctpmv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ctpmv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ctpmv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ctpmv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ctpmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 90:
            INFOT = 1
            xerclr()
            ctrsv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ctrsv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ctrsv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ctrsv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrsv((['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            ctrsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 100:
            INFOT = 1
            xerclr()
            ctbsv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ctbsv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ctbsv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ctbsv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctbsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ctbsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctbsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 110:
            INFOT = 1
            xerclr()
            ctpsv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ctpsv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ctpsv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ctpsv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ctpsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 120:
            INFOT = 1
            xerclr()
            cgerc(([-1], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            cgerc(([0], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cgerc(([0], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            cgerc(([0], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([0], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            cgerc(([2], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 130:
            INFOT = 1
            xerclr()
            cgeru(([-1], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            cgeru(([0], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cgeru(([0], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            cgeru(([0], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([0], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            cgeru(([2], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 140:
            INFOT = 1
            xerclr()
            cher((['/'], 0), ([0], 0), ([RALPHA], 0), (X, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            cher((['U'], 0), ([-1], 0), ([RALPHA], 0), (X, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cher((['U'], 0), ([0], 0), ([RALPHA], 0), (X, 0), ([0], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            cher((['U'], 0), ([2], 0), ([RALPHA], 0), (X, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 150:
            INFOT = 1
            xerclr()
            chpr((['/'], 0), ([0], 0), ([RALPHA], 0), (X, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            chpr((['U'], 0), ([-1], 0), ([RALPHA], 0), (X, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            chpr((['U'], 0), ([0], 0), ([RALPHA], 0), (X, 0), ([0], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 160:
            INFOT = 1
            xerclr()
            cher2((['/'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            cher2((['U'], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cher2((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            cher2((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([0], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            cher2((['U'], 0), ([2], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
            continue
        if _p1 == 170:
            INFOT = 1
            xerclr()
            chpr2((['/'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            chpr2((['U'], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            chpr2((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (Y, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            chpr2((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([0], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 180
        if _p1 == 180:
            if KPRINT >= 2:
                xerdmp()
                if not FATAL_[oFATAL]:
                    _io.write(NOUT, "' ', A6, ' PASSED THE TESTS OF ERROR-EXITS'", [SRNAMT])
                else:
                    _io.write(NOUT, "' ******* ', A6, ' FAILED THE TESTS OF ERROR-EXITS *****',      '**'", [SRNAMT])
            xsetf((KONTRL_, 0))
            return
        break

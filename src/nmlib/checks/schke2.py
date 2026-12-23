from .._rt import _io
from .chkxer import chkxer
from ..routines.sgbmv import sgbmv
from ..routines.sgemv import sgemv
from ..routines.sger import sger
from ..routines.ssbmv import ssbmv
from ..routines.sspmv import sspmv
from ..routines.sspr import sspr
from ..routines.sspr2 import sspr2
from ..routines.ssymv import ssymv
from ..routines.ssyr import ssyr
from ..routines.ssyr2 import ssyr2
from ..routines.stbmv import stbmv
from ..routines.stbsv import stbsv
from ..routines.stpmv import stpmv
from ..routines.stpsv import stpsv
from ..routines.strmv import strmv
from ..routines.strsv import strsv
from ..routines.xerclr import xerclr
from ..routines.xerdmp import xerdmp
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def schke2(_ISNUM, _SRNAMT, _NOUT, _KPRINT, _FATAL):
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
            sgemv((['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            sgemv((['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            sgemv((['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            sgemv((['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            sgemv((['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            sgemv((['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 20:
            INFOT = 1
            xerclr()
            sgbmv((['/'], 0), ([0], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            sgbmv((['N'], 0), ([-1], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            sgbmv((['N'], 0), ([0], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            sgbmv((['N'], 0), ([0], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            sgbmv((['N'], 0), ([2], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            sgbmv((['N'], 0), ([0], 0), ([0], 0), ([1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            sgbmv((['N'], 0), ([0], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            sgbmv((['N'], 0), ([0], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 30:
            INFOT = 1
            xerclr()
            ssymv((['/'], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ssymv((['U'], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ssymv((['U'], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssymv((['U'], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            ssymv((['U'], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 40:
            INFOT = 1
            xerclr()
            ssbmv((['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ssbmv((['U'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ssbmv((['U'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ssbmv((['U'], 0), ([0], 0), ([1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            ssbmv((['U'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ssbmv((['U'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 50:
            INFOT = 1
            xerclr()
            sspmv((['/'], 0), ([0], 0), ([ALPHA], 0), (A, 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            sspmv((['U'], 0), ([-1], 0), ([ALPHA], 0), (A, 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            sspmv((['U'], 0), ([0], 0), ([ALPHA], 0), (A, 0), (X, 0), ([0], 0), ([BETA], 0), (Y, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            sspmv((['U'], 0), ([0], 0), ([ALPHA], 0), (A, 0), (X, 0), ([1], 0), ([BETA], 0), (Y, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 60:
            INFOT = 1
            xerclr()
            strmv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            strmv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            strmv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            strmv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strmv((['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            strmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 70:
            INFOT = 1
            xerclr()
            stbmv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            stbmv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            stbmv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            stbmv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            stbmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            stbmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            stbmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 80:
            INFOT = 1
            xerclr()
            stpmv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            stpmv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            stpmv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            stpmv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            stpmv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 90:
            INFOT = 1
            xerclr()
            strsv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            strsv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            strsv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            strsv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strsv((['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            strsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 100:
            INFOT = 1
            xerclr()
            stbsv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            stbsv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            stbsv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            stbsv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            stbsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            stbsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([1], 0), (A, 0), ([1], 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            stbsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), (A, 0), ([1], 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 110:
            INFOT = 1
            xerclr()
            stpsv((['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            stpsv((['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            stpsv((['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            stpsv((['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), (A, 0), (X, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            stpsv((['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), (A, 0), (X, 0), ([0], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 120:
            INFOT = 1
            xerclr()
            sger(([-1], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            sger(([0], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            sger(([0], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            sger(([0], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([0], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            sger(([2], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 130:
            INFOT = 1
            xerclr()
            ssyr((['/'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ssyr((['U'], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ssyr((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssyr((['U'], 0), ([2], 0), ([ALPHA], 0), (X, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 140:
            INFOT = 1
            xerclr()
            sspr((['/'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            sspr((['U'], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            sspr((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 150:
            INFOT = 1
            xerclr()
            ssyr2((['/'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ssyr2((['U'], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ssyr2((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssyr2((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([0], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ssyr2((['U'], 0), ([2], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 170
            continue
        if _p1 == 160:
            INFOT = 1
            xerclr()
            sspr2((['/'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            sspr2((['U'], 0), ([-1], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            sspr2((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([0], 0), (Y, 0), ([1], 0), (A, 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            sspr2((['U'], 0), ([0], 0), ([ALPHA], 0), (X, 0), ([1], 0), (Y, 0), ([0], 0), (A, 0))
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

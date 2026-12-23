from .._rt import _io
from .chkxer import chkxer
from ..routines.sgemm import sgemm
from ..routines.ssymm import ssymm
from ..routines.ssyr2k import ssyr2k
from ..routines.ssyrk import ssyrk
from ..routines.strmm import strmm
from ..routines.strsm import strsm
from ..routines.xerclr import xerclr
from ..routines.xerdmp import xerdmp
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def schke3(_ISNUM, _SRNAMT, _NOUT, _KPRINT, _FATAL):
    """Test the error exits from the Level 3 Blas."""
    ISNUM = _ISNUM[0][_ISNUM[1]]
    SRNAMT = _SRNAMT[0][_SRNAMT[1]]
    NOUT = _NOUT[0][_NOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    FATAL_, oFATAL = _FATAL
    KONTRL_ = [0]
    INFOT = 0
    ALPHA = BETA = 0.0
    A = [0.0]*301
    B = [0.0]*301
    C = [0.0]*301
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
            _p1 = 10
        if _p1 == 10:
            INFOT = 1
            xerclr()
            sgemm((['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 1
            xerclr()
            sgemm((['/'], 0), (['T'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            sgemm((['N'], 0), (['/'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            sgemm((['T'], 0), (['/'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            sgemm((['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            sgemm((['N'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            sgemm((['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            sgemm((['T'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            sgemm((['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            sgemm((['N'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            sgemm((['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            sgemm((['T'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            sgemm((['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            sgemm((['N'], 0), (['T'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            sgemm((['T'], 0), (['N'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            sgemm((['T'], 0), (['T'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            sgemm((['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            sgemm((['N'], 0), (['T'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            sgemm((['T'], 0), (['N'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            sgemm((['T'], 0), (['T'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            sgemm((['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            sgemm((['T'], 0), (['N'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            sgemm((['N'], 0), (['T'], 0), ([0], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            sgemm((['T'], 0), (['T'], 0), ([0], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            sgemm((['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            sgemm((['N'], 0), (['T'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            sgemm((['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            sgemm((['T'], 0), (['T'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 70
            continue
        if _p1 == 20:
            INFOT = 1
            xerclr()
            ssymm((['/'], 0), (['U'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ssymm((['L'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ssymm((['L'], 0), (['U'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ssymm((['R'], 0), (['U'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ssymm((['L'], 0), (['L'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ssymm((['R'], 0), (['L'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ssymm((['L'], 0), (['U'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ssymm((['R'], 0), (['U'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ssymm((['L'], 0), (['L'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ssymm((['R'], 0), (['L'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssymm((['L'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssymm((['R'], 0), (['U'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssymm((['L'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssymm((['R'], 0), (['L'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ssymm((['L'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ssymm((['R'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ssymm((['L'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ssymm((['R'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            ssymm((['L'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            ssymm((['R'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            ssymm((['L'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            ssymm((['R'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 70
            continue
        if _p1 == 30:
            INFOT = 1
            xerclr()
            strmm((['/'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            strmm((['L'], 0), (['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            strmm((['L'], 0), (['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            strmm((['L'], 0), (['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strmm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strmm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strmm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strmm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strmm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strmm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strmm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strmm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strmm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strmm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strmm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strmm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strmm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strmm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strmm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strmm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strmm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strmm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strmm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strmm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strmm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strmm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strmm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strmm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strmm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strmm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strmm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strmm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strmm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strmm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strmm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strmm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 70
            continue
        if _p1 == 40:
            INFOT = 1
            xerclr()
            strsm((['/'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            strsm((['L'], 0), (['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            strsm((['L'], 0), (['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            strsm((['L'], 0), (['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strsm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strsm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strsm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strsm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strsm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strsm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strsm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            strsm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strsm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strsm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strsm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strsm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strsm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strsm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strsm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            strsm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strsm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strsm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strsm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strsm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strsm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strsm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strsm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            strsm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strsm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strsm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strsm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strsm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strsm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strsm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strsm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            strsm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 70
            continue
        if _p1 == 50:
            INFOT = 1
            xerclr()
            ssyrk((['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ssyrk((['U'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ssyrk((['U'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ssyrk((['U'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ssyrk((['L'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ssyrk((['L'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ssyrk((['U'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ssyrk((['U'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ssyrk((['L'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ssyrk((['L'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssyrk((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssyrk((['U'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssyrk((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssyrk((['L'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            ssyrk((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            ssyrk((['U'], 0), (['T'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            ssyrk((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            ssyrk((['L'], 0), (['T'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 70
            continue
        if _p1 == 60:
            INFOT = 1
            xerclr()
            ssyr2k((['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ssyr2k((['U'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ssyr2k((['U'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ssyr2k((['U'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ssyr2k((['L'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ssyr2k((['L'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ssyr2k((['U'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ssyr2k((['U'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ssyr2k((['L'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ssyr2k((['L'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssyr2k((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssyr2k((['U'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssyr2k((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            ssyr2k((['L'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ssyr2k((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ssyr2k((['U'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ssyr2k((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ssyr2k((['L'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            ssyr2k((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            ssyr2k((['U'], 0), (['T'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            ssyr2k((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            ssyr2k((['L'], 0), (['T'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 70
        if _p1 == 70:
            if KPRINT >= 2:
                xerdmp()
                if not FATAL_[oFATAL]:
                    _io.write(NOUT, "' ', A6, ' PASSED THE TESTS OF ERROR-EXITS'", [SRNAMT])
                else:
                    _io.write(NOUT, "' ******* ', A6, ' FAILED THE TESTS OF ERROR-EXITS *****',      '**'", [SRNAMT])
            xsetf((KONTRL_, 0))
            return
        break

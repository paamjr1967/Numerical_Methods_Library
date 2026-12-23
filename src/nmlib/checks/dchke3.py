from .._rt import _io
from .chkxer import chkxer
from ..routines.dgemm import dgemm
from ..routines.dsymm import dsymm
from ..routines.dsyr2k import dsyr2k
from ..routines.dsyrk import dsyrk
from ..routines.dtrmm import dtrmm
from ..routines.dtrsm import dtrsm
from ..routines.xerclr import xerclr
from ..routines.xerdmp import xerdmp
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def dchke3(_ISNUM, _SRNAMT, _NOUT, _KPRINT, _FATAL):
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
            dgemm((['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 1
            xerclr()
            dgemm((['/'], 0), (['T'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dgemm((['N'], 0), (['/'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dgemm((['T'], 0), (['/'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dgemm((['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dgemm((['N'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dgemm((['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dgemm((['T'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dgemm((['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dgemm((['N'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dgemm((['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dgemm((['T'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dgemm((['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dgemm((['N'], 0), (['T'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dgemm((['T'], 0), (['N'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dgemm((['T'], 0), (['T'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            dgemm((['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            dgemm((['N'], 0), (['T'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            dgemm((['T'], 0), (['N'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            dgemm((['T'], 0), (['T'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            dgemm((['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            dgemm((['T'], 0), (['N'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            dgemm((['N'], 0), (['T'], 0), ([0], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            dgemm((['T'], 0), (['T'], 0), ([0], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            dgemm((['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            dgemm((['N'], 0), (['T'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            dgemm((['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            dgemm((['T'], 0), (['T'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 70
            continue
        if _p1 == 20:
            INFOT = 1
            xerclr()
            dsymm((['/'], 0), (['U'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dsymm((['L'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dsymm((['L'], 0), (['U'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dsymm((['R'], 0), (['U'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dsymm((['L'], 0), (['L'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dsymm((['R'], 0), (['L'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dsymm((['L'], 0), (['U'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dsymm((['R'], 0), (['U'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dsymm((['L'], 0), (['L'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dsymm((['R'], 0), (['L'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsymm((['L'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsymm((['R'], 0), (['U'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsymm((['L'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsymm((['R'], 0), (['L'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dsymm((['L'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dsymm((['R'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dsymm((['L'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dsymm((['R'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            dsymm((['L'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            dsymm((['R'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            dsymm((['L'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            dsymm((['R'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 70
            continue
        if _p1 == 30:
            INFOT = 1
            xerclr()
            dtrmm((['/'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dtrmm((['L'], 0), (['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dtrmm((['L'], 0), (['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dtrmm((['L'], 0), (['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrmm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrmm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrmm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrmm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrmm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrmm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrmm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrmm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrmm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrmm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrmm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrmm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrmm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrmm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrmm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrmm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrmm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrmm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrmm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrmm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrmm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrmm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrmm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrmm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrmm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrmm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrmm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrmm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrmm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrmm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrmm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrmm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 70
            continue
        if _p1 == 40:
            INFOT = 1
            xerclr()
            dtrsm((['/'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dtrsm((['L'], 0), (['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dtrsm((['L'], 0), (['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dtrsm((['L'], 0), (['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrsm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrsm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrsm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrsm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrsm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrsm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrsm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            dtrsm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrsm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrsm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrsm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrsm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrsm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrsm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrsm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            dtrsm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrsm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrsm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrsm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrsm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrsm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrsm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrsm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dtrsm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrsm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrsm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrsm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrsm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrsm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrsm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrsm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            dtrsm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 70
            continue
        if _p1 == 50:
            INFOT = 1
            xerclr()
            dsyrk((['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dsyrk((['U'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dsyrk((['U'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dsyrk((['U'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dsyrk((['L'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dsyrk((['L'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dsyrk((['U'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dsyrk((['U'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dsyrk((['L'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dsyrk((['L'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsyrk((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsyrk((['U'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsyrk((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsyrk((['L'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            dsyrk((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            dsyrk((['U'], 0), (['T'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            dsyrk((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            dsyrk((['L'], 0), (['T'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 70
            continue
        if _p1 == 60:
            INFOT = 1
            xerclr()
            dsyr2k((['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            dsyr2k((['U'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dsyr2k((['U'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dsyr2k((['U'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dsyr2k((['L'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            dsyr2k((['L'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dsyr2k((['U'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dsyr2k((['U'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dsyr2k((['L'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            dsyr2k((['L'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsyr2k((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsyr2k((['U'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsyr2k((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            dsyr2k((['L'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dsyr2k((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dsyr2k((['U'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dsyr2k((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            dsyr2k((['L'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            dsyr2k((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            dsyr2k((['U'], 0), (['T'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            dsyr2k((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            dsyr2k((['L'], 0), (['T'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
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

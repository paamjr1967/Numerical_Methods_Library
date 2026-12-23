from .._rt import _io
from ..routines.cgemm import cgemm
from ..routines.chemm import chemm
from ..routines.cher2k import cher2k
from ..routines.cherk import cherk
from .chkxer import chkxer
from ..routines.csymm import csymm
from ..routines.csyr2k import csyr2k
from ..routines.csyrk import csyrk
from ..routines.ctrmm import ctrmm
from ..routines.ctrsm import ctrsm
from ..routines.xerclr import xerclr
from ..routines.xerdmp import xerdmp
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def cchke3(_ISNUM, _SRNAMT, _NOUT, _KPRINT, _FATAL):
    """Test the error exits from the Level 3 Blas."""
    ISNUM = _ISNUM[0][_ISNUM[1]]
    SRNAMT = _SRNAMT[0][_SRNAMT[1]]
    NOUT = _NOUT[0][_NOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    FATAL_, oFATAL = _FATAL
    KONTRL_ = [0]
    INFOT = 0
    ALPHA = BETA = complex(0.0, 0.0)
    RALPHA = RBETA = 0.0
    A = [complex(0.0, 0.0)]*302
    B = [complex(0.0, 0.0)]*302
    C = [complex(0.0, 0.0)]*302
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
            _p1 = 10
        if _p1 == 10:
            INFOT = 1
            xerclr()
            cgemm((['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 1
            xerclr()
            cgemm((['/'], 0), (['C'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 1
            xerclr()
            cgemm((['/'], 0), (['T'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            cgemm((['N'], 0), (['/'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            cgemm((['C'], 0), (['/'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            cgemm((['T'], 0), (['/'], 0), ([0], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cgemm((['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cgemm((['N'], 0), (['C'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cgemm((['N'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cgemm((['C'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cgemm((['C'], 0), (['C'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cgemm((['C'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cgemm((['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cgemm((['T'], 0), (['C'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cgemm((['T'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cgemm((['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cgemm((['N'], 0), (['C'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cgemm((['N'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cgemm((['C'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cgemm((['C'], 0), (['C'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cgemm((['C'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cgemm((['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cgemm((['T'], 0), (['C'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cgemm((['T'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cgemm((['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cgemm((['N'], 0), (['C'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cgemm((['N'], 0), (['T'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cgemm((['C'], 0), (['N'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cgemm((['C'], 0), (['C'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cgemm((['C'], 0), (['T'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cgemm((['T'], 0), (['N'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cgemm((['T'], 0), (['C'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            cgemm((['T'], 0), (['T'], 0), ([0], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            cgemm((['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            cgemm((['N'], 0), (['C'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            cgemm((['N'], 0), (['T'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            cgemm((['C'], 0), (['N'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            cgemm((['C'], 0), (['C'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            cgemm((['C'], 0), (['T'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            cgemm((['T'], 0), (['N'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            cgemm((['T'], 0), (['C'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 8
            xerclr()
            cgemm((['T'], 0), (['T'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cgemm((['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cgemm((['C'], 0), (['N'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cgemm((['T'], 0), (['N'], 0), ([0], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cgemm((['N'], 0), (['C'], 0), ([0], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cgemm((['C'], 0), (['C'], 0), ([0], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cgemm((['T'], 0), (['C'], 0), ([0], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cgemm((['N'], 0), (['T'], 0), ([0], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cgemm((['C'], 0), (['T'], 0), ([0], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cgemm((['T'], 0), (['T'], 0), ([0], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            cgemm((['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            cgemm((['N'], 0), (['C'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            cgemm((['N'], 0), (['T'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            cgemm((['C'], 0), (['N'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            cgemm((['C'], 0), (['C'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            cgemm((['C'], 0), (['T'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            cgemm((['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            cgemm((['T'], 0), (['C'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 13
            xerclr()
            cgemm((['T'], 0), (['T'], 0), ([2], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 100
            continue
        if _p1 == 20:
            INFOT = 1
            xerclr()
            chemm((['/'], 0), (['U'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            chemm((['L'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            chemm((['L'], 0), (['U'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            chemm((['R'], 0), (['U'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            chemm((['L'], 0), (['L'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            chemm((['R'], 0), (['L'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            chemm((['L'], 0), (['U'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            chemm((['R'], 0), (['U'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            chemm((['L'], 0), (['L'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            chemm((['R'], 0), (['L'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            chemm((['L'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            chemm((['R'], 0), (['U'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            chemm((['L'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            chemm((['R'], 0), (['L'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            chemm((['L'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            chemm((['R'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            chemm((['L'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            chemm((['R'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            chemm((['L'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            chemm((['R'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            chemm((['L'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            chemm((['R'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 100
            continue
        if _p1 == 30:
            INFOT = 1
            xerclr()
            csymm((['/'], 0), (['U'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            csymm((['L'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            csymm((['L'], 0), (['U'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            csymm((['R'], 0), (['U'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            csymm((['L'], 0), (['L'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            csymm((['R'], 0), (['L'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            csymm((['L'], 0), (['U'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            csymm((['R'], 0), (['U'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            csymm((['L'], 0), (['L'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            csymm((['R'], 0), (['L'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            csymm((['L'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            csymm((['R'], 0), (['U'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            csymm((['L'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            csymm((['R'], 0), (['L'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            csymm((['L'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            csymm((['R'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            csymm((['L'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            csymm((['R'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            csymm((['L'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            csymm((['R'], 0), (['U'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            csymm((['L'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            csymm((['R'], 0), (['L'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 100
            continue
        if _p1 == 40:
            INFOT = 1
            xerclr()
            ctrmm((['/'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ctrmm((['L'], 0), (['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrmm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrmm((['R'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrmm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrmm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrmm((['L'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrmm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrmm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrmm((['R'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrmm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrmm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrmm((['R'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrmm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrmm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrmm((['L'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrmm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrmm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrmm((['R'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrmm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrmm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrmm((['R'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrmm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrmm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrmm((['L'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrmm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrmm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrmm((['R'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrmm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrmm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrmm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrmm((['R'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrmm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrmm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrmm((['L'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrmm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrmm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrmm((['R'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrmm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 100
            continue
        if _p1 == 50:
            INFOT = 1
            xerclr()
            ctrsm((['/'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            ctrsm((['L'], 0), (['/'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['N'], 0), (['/'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrsm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrsm((['R'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrsm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrsm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrsm((['L'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrsm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrsm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrsm((['R'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 5
            xerclr()
            ctrsm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrsm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrsm((['R'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrsm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrsm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrsm((['L'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrsm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrsm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrsm((['R'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 6
            xerclr()
            ctrsm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrsm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrsm((['R'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrsm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrsm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrsm((['L'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrsm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrsm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrsm((['R'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            ctrsm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrsm((['L'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrsm((['R'], 0), (['U'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrsm((['R'], 0), (['U'], 0), (['C'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrsm((['R'], 0), (['U'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrsm((['L'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrsm((['L'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrsm((['L'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrsm((['R'], 0), (['L'], 0), (['N'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrsm((['R'], 0), (['L'], 0), (['C'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 11
            xerclr()
            ctrsm((['R'], 0), (['L'], 0), (['T'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 100
            continue
        if _p1 == 60:
            INFOT = 1
            xerclr()
            cherk((['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            cherk((['U'], 0), (['T'], 0), ([0], 0), ([0], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cherk((['U'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cherk((['U'], 0), (['C'], 0), ([-1], 0), ([0], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cherk((['L'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cherk((['L'], 0), (['C'], 0), ([-1], 0), ([0], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cherk((['U'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cherk((['U'], 0), (['C'], 0), ([0], 0), ([-1], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cherk((['L'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cherk((['L'], 0), (['C'], 0), ([0], 0), ([-1], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            cherk((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            cherk((['U'], 0), (['C'], 0), ([0], 0), ([2], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            cherk((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            cherk((['L'], 0), (['C'], 0), ([0], 0), ([2], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cherk((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([RALPHA], 0), (A, 0), ([2], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cherk((['U'], 0), (['C'], 0), ([2], 0), ([0], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cherk((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([RALPHA], 0), (A, 0), ([2], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            cherk((['L'], 0), (['C'], 0), ([2], 0), ([0], 0), ([RALPHA], 0), (A, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 100
            continue
        if _p1 == 70:
            INFOT = 1
            xerclr()
            csyrk((['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            csyrk((['U'], 0), (['C'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            csyrk((['U'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            csyrk((['U'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            csyrk((['L'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            csyrk((['L'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            csyrk((['U'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            csyrk((['U'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            csyrk((['L'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            csyrk((['L'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            csyrk((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            csyrk((['U'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            csyrk((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            csyrk((['L'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            csyrk((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            csyrk((['U'], 0), (['T'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            csyrk((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 10
            xerclr()
            csyrk((['L'], 0), (['T'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 100
            continue
        if _p1 == 80:
            INFOT = 1
            xerclr()
            cher2k((['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            cher2k((['U'], 0), (['T'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cher2k((['U'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cher2k((['U'], 0), (['C'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cher2k((['L'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            cher2k((['L'], 0), (['C'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cher2k((['U'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cher2k((['U'], 0), (['C'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cher2k((['L'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            cher2k((['L'], 0), (['C'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            cher2k((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            cher2k((['U'], 0), (['C'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            cher2k((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            cher2k((['L'], 0), (['C'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            cher2k((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            cher2k((['U'], 0), (['C'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            cher2k((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            cher2k((['L'], 0), (['C'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            cher2k((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            cher2k((['U'], 0), (['C'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            cher2k((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            cher2k((['L'], 0), (['C'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([RBETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 100
            continue
        if _p1 == 90:
            INFOT = 1
            xerclr()
            csyr2k((['/'], 0), (['N'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 2
            xerclr()
            csyr2k((['U'], 0), (['C'], 0), ([0], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            csyr2k((['U'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            csyr2k((['U'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            csyr2k((['L'], 0), (['N'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 3
            xerclr()
            csyr2k((['L'], 0), (['T'], 0), ([-1], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            csyr2k((['U'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            csyr2k((['U'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            csyr2k((['L'], 0), (['N'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 4
            xerclr()
            csyr2k((['L'], 0), (['T'], 0), ([0], 0), ([-1], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            csyr2k((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            csyr2k((['U'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            csyr2k((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 7
            xerclr()
            csyr2k((['L'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            csyr2k((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            csyr2k((['U'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            csyr2k((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([2], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 9
            xerclr()
            csyr2k((['L'], 0), (['T'], 0), ([0], 0), ([2], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            csyr2k((['U'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            csyr2k((['U'], 0), (['T'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            csyr2k((['L'], 0), (['N'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([2], 0), (B, 0), ([2], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            INFOT = 12
            xerclr()
            csyr2k((['L'], 0), (['T'], 0), ([2], 0), ([0], 0), ([ALPHA], 0), (A, 0), ([1], 0), (B, 0), ([1], 0), ([BETA], 0), (C, 0), ([1], 0))
            chkxer(_SRNAMT, ([INFOT], 0), _NOUT, _FATAL, _KPRINT)
            _p1 = 100
        if _p1 == 100:
            if KPRINT >= 2:
                xerdmp()
                if not FATAL_[oFATAL]:
                    _io.write(NOUT, "' ', A6, ' PASSED THE TESTS OF ERROR-EXITS'", [SRNAMT])
                else:
                    _io.write(NOUT, "' ******* ', A6, ' FAILED THE TESTS OF ERROR-EXITS *****',      '**'", [SRNAMT])
            xsetf((KONTRL_, 0))
            return
        break

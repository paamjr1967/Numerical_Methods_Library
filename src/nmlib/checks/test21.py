from .._rt import _io, _stop
from .cgeqc import cgeqc
from .dgeqc import dgeqc
from ..routines.i1mach import i1mach
from .sgeqc import sgeqc
from ..routines.xermax import xermax
from ..routines.xsetf import xsetf
from ..routines.xsetun import xsetun

def test21():
    """Driver for testing SLATEC subprograms"""
    NERR_ = [0]
    KPRINT = LIN = LUN = NFAIL = 0
    LUN = i1mach(([2], 0))
    LIN = i1mach(([1], 0))
    NFAIL = 0
    _rd1 = _io.read(LIN, '(I1)')
    KPRINT = _rd1.next('I')
    xermax(([1000], 0))
    xsetun(([LUN], 0))
    if KPRINT <= 1:
        xsetf(([0], 0))
    else:
        xsetf(([1], 0))
    sgeqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    dgeqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    cgeqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    if NFAIL == 0:
        _io.write(LUN, "/' --------------TEST21 PASSED ALL TESTS----------------'", [])
    else:
        _io.write(LUN, "/' ************* WARNING -- ', I5,                                ' TEST(S) FAILED IN PROGRAM TEST21 *************'", [NFAIL])
    _stop('TEST21')

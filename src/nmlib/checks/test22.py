from .._rt import _io, _stop
from .cqck import cqck
from .dqck import dqck
from ..routines.i1mach import i1mach
from .sqck import sqck
from ..routines.xermax import xermax
from ..routines.xsetf import xsetf
from ..routines.xsetun import xsetun

def test22():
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
    sqck(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    dqck(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    cqck(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    if NFAIL == 0:
        _io.write(LUN, "/' --------------TEST22 PASSED ALL TESTS----------------'", [])
    else:
        _io.write(LUN, "/' ************* WARNING -- ', I5,                                ' TEST(S) FAILED IN PROGRAM TEST22 *************'", [NFAIL])
    _stop('TEST22')

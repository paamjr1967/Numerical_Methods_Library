from .._rt import _io, _stop
from ..routines.i1mach import i1mach
from .sdqck import sdqck
from ..routines.xermax import xermax
from ..routines.xsetf import xsetf
from ..routines.xsetun import xsetun

def test45():
    """Driver for testing SLATEC subprograms SDRIV1  SDRIV2  SDRIV3"""
    IPASS_ = [0]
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
    sdqck(([LUN], 0), ([KPRINT], 0), (IPASS_, 0))
    if IPASS_[0] == 0:
        NFAIL = NFAIL + 1
    if NFAIL == 0:
        _io.write(LUN, "/' --------------TEST45 PASSED ALL TESTS----------------'", [])
    else:
        _io.write(LUN, "/' ************* WARNING -- ', I5,                                ' TEST(S) FAILED IN PROGRAM TEST45 *************'", [NFAIL])
    _stop('TEST45')

from .._rt import _io, _stop
from .cblat2 import cblat2
from .cblat3 import cblat3
from ..routines.i1mach import i1mach
from ..routines.xermax import xermax
from ..routines.xsetf import xsetf
from ..routines.xsetun import xsetun

def test20():
    """Driver for testing SLATEC subprograms"""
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
    cblat2(([LUN], 0), ([KPRINT], 0), (IPASS_, 0))
    if IPASS_[0] == 0:
        NFAIL = NFAIL + 1
    cblat3(([LUN], 0), ([KPRINT], 0), (IPASS_, 0))
    if IPASS_[0] == 0:
        NFAIL = NFAIL + 1
    if NFAIL == 0:
        _io.write(LUN, "/' --------------TEST20 PASSED ALL TESTS----------------'", [])
    else:
        _io.write(LUN, "/' ************* WARNING -- ', I5,                                ' TEST(S) FAILED IN PROGRAM TEST20 *************'", [NFAIL])
    _stop('TEST20')

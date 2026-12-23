from .._rt import _io, _stop
from .dbikck import dbikck
from .dbjyck import dbjyck
from .deg8ck import deg8ck
from ..routines.i1mach import i1mach
from ..routines.xermax import xermax
from ..routines.xsetf import xsetf
from ..routines.xsetun import xsetun

def test06():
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
    deg8ck(([LUN], 0), ([KPRINT], 0), (IPASS_, 0))
    if IPASS_[0] == 0:
        NFAIL = NFAIL + 1
    dbikck(([LUN], 0), ([KPRINT], 0), (IPASS_, 0))
    if IPASS_[0] == 0:
        NFAIL = NFAIL + 1
    dbjyck(([LUN], 0), ([KPRINT], 0), (IPASS_, 0))
    if IPASS_[0] == 0:
        NFAIL = NFAIL + 1
    if NFAIL == 0:
        _io.write(LUN, "/' --------------TEST06 PASSED ALL TESTS----------------'", [])
    else:
        _io.write(LUN, "/' ************* WARNING -- ', I5,                                ' TEST(S) FAILED IN PROGRAM TEST06  *************'", [NFAIL])
    _stop('TEST06')

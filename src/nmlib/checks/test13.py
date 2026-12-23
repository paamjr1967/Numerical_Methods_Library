from .._rt import _io, _stop
from ..routines.i1mach import i1mach
from .qcrc import qcrc
from .qcrd import qcrd
from .qcrf import qcrf
from .qcrj import qcrj
from ..routines.xermax import xermax
from ..routines.xsetf import xsetf
from ..routines.xsetun import xsetun

def test13():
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
    qcrc(([LUN], 0), ([KPRINT], 0), (IPASS_, 0))
    if IPASS_[0] == 0:
        NFAIL = NFAIL + 1
    qcrd(([LUN], 0), ([KPRINT], 0), (IPASS_, 0))
    if IPASS_[0] == 0:
        NFAIL = NFAIL + 1
    qcrf(([LUN], 0), ([KPRINT], 0), (IPASS_, 0))
    if IPASS_[0] == 0:
        NFAIL = NFAIL + 1
    qcrj(([LUN], 0), ([KPRINT], 0), (IPASS_, 0))
    if IPASS_[0] == 0:
        NFAIL = NFAIL + 1
    if NFAIL == 0:
        _io.write(LUN, "/' --------------TEST13 PASSED ALL TESTS----------------'", [])
    else:
        _io.write(LUN, "/' ************* WARNING -- ', I5,                                ' TEST(S) FAILED IN PROGRAM TEST13  *************'", [NFAIL])
    _stop('TEST13')

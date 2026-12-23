from .._rt import _io, _stop
from .cchqc import cchqc
from .cgbqc import cgbqc
from .cgeck import cgeck
from .cgtqc import cgtqc
from .chiqc import chiqc
from .chpqc import chpqc
from .cpbqc import cpbqc
from .cpoqc import cpoqc
from .cppqc import cppqc
from .cptqc import cptqc
from .cqrqc import cqrqc
from .csiqc import csiqc
from .cspqc import cspqc
from .csvqc import csvqc
from .ctrqc import ctrqc
from ..routines.i1mach import i1mach
from ..routines.xermax import xermax
from ..routines.xsetf import xsetf
from ..routines.xsetun import xsetun

def test23():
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
    cgeck(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    cgbqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    cpoqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    cppqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    cpbqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    csiqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    cspqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    chiqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    chpqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    ctrqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    cgtqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    cptqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    cchqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    cqrqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    csvqc(([LUN], 0), ([KPRINT], 0), (NERR_, 0))
    NFAIL = NFAIL + NERR_[0]
    if NFAIL == 0:
        _io.write(LUN, "/' --------------TEST23 PASSED ALL TESTS----------------'", [])
    else:
        _io.write(LUN, "/' ************* WARNING -- ', I5,                                ' TEST(S) FAILED IN PROGRAM TEST23 *************'", [NFAIL])
    _stop('TEST23')

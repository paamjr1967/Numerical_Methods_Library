from .._rt import _io, _scmp
from ..routines.aaaaaa import aaaaaa

def qc6a(_LUN, _KPRINT, _IPASS):
    """Test subroutine AAAAAA."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    VER_ = ['                ']
    if KPRINT >= 3:
        _io.write(LUN, "'1' // ' CODE TO TEST SLATEC ROUTINE AAAAAA'", [])
    aaaaaa((VER_, 0))
    if _scmp(VER_[0], ' 4.1            ') == 0:
        IPASS_[oIPASS] = 1
        if KPRINT >= 3:
            _io.write(LUN, "/ ' QC6A RESULTS'", [])
            _io.write(LUN, "' *** Passed -- version number = ', A16", [VER_[0]])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 3:
            _io.write(LUN, "/ ' QC6A RESULTS'", [])
        if KPRINT >= 2:
            _io.write(LUN, "' *** Failed -- version number from AAAAAA = ', A16,              ' but expected version number = ', A16", [VER_[0], ' 4.1            '])
    if KPRINT >= 2 and IPASS_[oIPASS] == 1:
        _io.write(LUN, "/' ************QC6A   PASSED  ALL TESTS ****************'", [])
    if KPRINT >= 1 and IPASS_[oIPASS] == 0:
        _io.write(LUN, "/' ************QC6A   FAILED SOME TESTS ****************'", [])
    return

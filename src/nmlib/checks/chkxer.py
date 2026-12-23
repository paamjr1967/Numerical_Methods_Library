from .._rt import _io
from ..routines.numxer import numxer

def chkxer(_SRNAMT, _INFOT, _NOUT, _FATAL, _KPRINT):
    """Test whether an error has been detected."""
    SRNAMT = _SRNAMT[0][_SRNAMT[1]]
    INFOT = _INFOT[0][_INFOT[1]]
    NOUT = _NOUT[0][_NOUT[1]]
    FATAL_, oFATAL = _FATAL
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NERR_ = [0]
    if numxer((NERR_, 0)) != INFOT:
        FATAL_[oFATAL] = True
        if KPRINT >= 3:
            _io.write(NOUT, "' ***** ILLEGAL VALUE OF PARAMETER NUMBER ', I2, ' NOT D',      'ETECTED BY ', A6, ' *****'", [INFOT, SRNAMT])
    return

from .._rt import _io, _pad, _scmp
from .i1mach import i1mach
from .xgetua import xgetua

KOUNTX_ = [0]
NMSG_ = [0]
LIBTAB = ['        ']*10
SUBTAB = ['        ']*10
MESTAB = ['                    ']*10
NERTAB = [0]*10
LEVTAB = [0]*10
KOUNT = [0]*10

def xersve(_LIBRAR, _SUBROU, _MESSG, _KFLAG, _NERR, _LEVEL, _ICOUNT):
    """Record that an error has occurred."""
    LIBRAR = _LIBRAR[0][_LIBRAR[1]]
    SUBROU = _SUBROU[0][_SUBROU[1]]
    MESSG = _MESSG[0][_MESSG[1]]
    KFLAG = _KFLAG[0][_KFLAG[1]]
    NERR = _NERR[0][_NERR[1]]
    LEVEL = _LEVEL[0][_LEVEL[1]]
    ICOUNT_, oICOUNT = _ICOUNT
    NUNIT_ = [0]
    LIB = SUB = '        '
    MES = '                    '
    KUNIT = IUNIT = I = 0
    LUN = [0]*5
    if KFLAG <= 0:
        if NMSG_[0] == 0:
            return
        xgetua((LUN, 0), (NUNIT_, 0))
        for KUNIT in range(1, NUNIT_[0] + 1):
            IUNIT = LUN[KUNIT-1]
            if IUNIT == 0:
                IUNIT = i1mach(([4], 0))
            _io.write(IUNIT, "'0          ERROR MESSAGE SUMMARY' /                         ' LIBRARY    SUBROUTINE MESSAGE START             NERR',          '     LEVEL     COUNT'", [])
            _r1 = range(1, NMSG_[0] + 1)
            for I in _r1:
                _io.write(IUNIT, '1X,A,3X,A,3X,A,3I10', [LIBTAB[I-1], SUBTAB[I-1], MESTAB[I-1], NERTAB[I-1], LEVTAB[I-1], KOUNT[I-1]])
            else: I = _r1.start + len(_r1)*_r1.step
            if KOUNTX_[0] != 0:
                _io.write(IUNIT, "'0OTHER ERRORS NOT INDIVIDUALLY TABULATED = ', I10", [KOUNTX_[0]])
            _io.write(IUNIT, '1X', [])
        if KFLAG == 0:
            NMSG_[0] = 0
            KOUNTX_[0] = 0
    else:
        LIB = _pad(LIBRAR, 8)
        SUB = _pad(SUBROU, 8)
        MES = _pad(MESSG, 20)
        _r2 = range(1, NMSG_[0] + 1)
        for I in _r2:
            if _scmp(LIB, LIBTAB[I-1]) == 0 and _scmp(SUB, SUBTAB[I-1]) == 0 and _scmp(MES, MESTAB[I-1]) == 0 and NERR == NERTAB[I-1] and LEVEL == LEVTAB[I-1]:
                KOUNT[I-1] = KOUNT[I-1] + 1
                ICOUNT_[oICOUNT] = KOUNT[I-1]
                return
        else: I = _r2.start + len(_r2)*_r2.step
        if NMSG_[0] < 10:
            NMSG_[0] = NMSG_[0] + 1
            LIBTAB[I-1] = _pad(LIB, 8)
            SUBTAB[I-1] = _pad(SUB, 8)
            MESTAB[I-1] = _pad(MES, 20)
            NERTAB[I-1] = NERR
            LEVTAB[I-1] = LEVEL
            KOUNT[I-1] = 1
            ICOUNT_[oICOUNT] = 1
        else:
            KOUNTX_[0] = KOUNTX_[0] + 1
            ICOUNT_[oICOUNT] = 0
    return

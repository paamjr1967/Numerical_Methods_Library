from .._rt import _io, _pad, _scmp, _setsub
from .fdump import fdump
from .j4save import j4save
from .xercnt import xercnt
from .xerhlt import xerhlt
from .xerprn import xerprn
from .xersve import xersve

def xermsg(_LIBRAR, _SUBROU, _MESSG, _NERR, _LEVEL):
    """Process error messages for SLATEC and other libraries."""
    LIBRAR = _LIBRAR[0][_LIBRAR[1]]
    SUBROU = _SUBROU[0][_SUBROU[1]]
    MESSG = _MESSG[0][_MESSG[1]]
    NERR = _NERR[0][_NERR[1]]
    LEVEL = _LEVEL[0][_LEVEL[1]]
    KDUMMY_ = [0]
    KOUNT_ = [0]
    XLIBR = XSUBR = '        '
    TEMP = '                                                                        '
    LFIRST = '                    '
    LKNTRL = MAXMES = I = LERR = LLEVEL = MKNTRL = LTEMP = 0
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            LKNTRL = j4save(([2], 0), ([0], 0), ([False], 0))
            MAXMES = j4save(([4], 0), ([0], 0), ([False], 0))
            if NERR < -9999999 or NERR > 99999999 or NERR == 0 or LEVEL < -1 or LEVEL > 2:
                xerprn(([' ***'], 0), ([-1], 0), (['FATAL ERROR IN...$$ ' + 'XERMSG -- INVALID ERROR NUMBER OR LEVEL$$ ' + 'JOB ABORT DUE TO FATAL ERROR.'], 0), ([72], 0))
                xersve(([' '], 0), ([' '], 0), ([' '], 0), ([0], 0), ([0], 0), ([0], 0), (KDUMMY_, 0))
                xerhlt(([' ***XERMSG -- INVALID INPUT'], 0))
                return
            I = j4save(([1], 0), _NERR, ([True], 0))
            xersve(_LIBRAR, _SUBROU, _MESSG, ([1], 0), _NERR, _LEVEL, (KOUNT_, 0))
            if LEVEL == -1 and KOUNT_[0] > 1:
                return
            XLIBR = _pad(LIBRAR, 8)
            XSUBR = _pad(SUBROU, 8)
            LFIRST = _pad(MESSG, 20)
            LERR = NERR
            LLEVEL = LEVEL
            xercnt(([XLIBR], 0), ([XSUBR], 0), ([LFIRST], 0), ([LERR], 0), ([LLEVEL], 0), ([LKNTRL], 0))
            LKNTRL = max(-2, min(2, LKNTRL))
            MKNTRL = abs(LKNTRL)
            if not (LEVEL < 2 and LKNTRL == 0):
                if LEVEL == 0 and KOUNT_[0] > MAXMES:
                    _p1 = 30
                    continue
                if LEVEL == 1 and KOUNT_[0] > MAXMES and MKNTRL == 1:
                    _p1 = 30
                    continue
                if LEVEL == 2 and KOUNT_[0] > max(1, MAXMES):
                    _p1 = 30
                    continue
                if LKNTRL != 0:
                    TEMP = _setsub(TEMP, 1, 21, 'MESSAGE FROM ROUTINE ')
                    I = min(len(SUBROU), 16)
                    TEMP = _setsub(TEMP, 22, 21 + I, SUBROU[:I])
                    TEMP = _setsub(TEMP, 22 + I, 33 + I, ' IN LIBRARY ')
                    LTEMP = 33 + I
                    I = min(len(LIBRAR), 16)
                    TEMP = _setsub(TEMP, LTEMP + 1, LTEMP + I, LIBRAR[:I])
                    TEMP = _setsub(TEMP, LTEMP + I + 1, LTEMP + I + 1, '.')
                    LTEMP = LTEMP + I + 1
                    xerprn(([' ***'], 0), ([-1], 0), ([TEMP[:LTEMP]], 0), ([72], 0))
                if LKNTRL > 0:
                    if LEVEL <= 0:
                        TEMP = _setsub(TEMP, 1, 20, 'INFORMATIVE MESSAGE,')
                        LTEMP = 20
                    elif LEVEL == 1:
                        TEMP = _setsub(TEMP, 1, 30, 'POTENTIALLY RECOVERABLE ERROR,')
                        LTEMP = 30
                    else:
                        TEMP = _setsub(TEMP, 1, 12, 'FATAL ERROR,')
                        LTEMP = 12
                    if MKNTRL == 2 and LEVEL >= 1 or MKNTRL == 1 and LEVEL == 2:
                        TEMP = _setsub(TEMP, LTEMP + 1, LTEMP + 14, ' PROG ABORTED,')
                        LTEMP = LTEMP + 14
                    else:
                        TEMP = _setsub(TEMP, LTEMP + 1, LTEMP + 16, ' PROG CONTINUES,')
                        LTEMP = LTEMP + 16
                    if LKNTRL > 0:
                        TEMP = _setsub(TEMP, LTEMP + 1, LTEMP + 20, ' TRACEBACK REQUESTED')
                        LTEMP = LTEMP + 20
                    else:
                        TEMP = _setsub(TEMP, LTEMP + 1, LTEMP + 24, ' TRACEBACK NOT REQUESTED')
                        LTEMP = LTEMP + 24
                    xerprn(([' ***'], 0), ([-1], 0), ([TEMP[:LTEMP]], 0), ([72], 0))
                xerprn(([' *  '], 0), ([-1], 0), _MESSG, ([72], 0))
                if LKNTRL > 0:
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            TEMP = _pad(_io.sformat("('ERROR NUMBER = ', I8)", [NERR]), 72)
                            _r3 = range(16, 23)
                            for I in _r3:
                                if _scmp(TEMP[I - 1:I], ' ') != 0:
                                    _p2 = 20
                                    _j = 20
                                    break
                            else: I = _r3.start + len(_r3)*_r3.step
                            if _j:
                                _j = 0; continue
                            _p2 = 20
                        if _p2 == 20:
                            xerprn(([' *  '], 0), ([-1], 0), ([TEMP[:15] + TEMP[I - 1:23]], 0), ([72], 0))
                            fdump()
                        break
                if LKNTRL != 0:
                    xerprn(([' *  '], 0), ([-1], 0), ([' '], 0), ([72], 0))
                    xerprn(([' ***'], 0), ([-1], 0), (['END OF MESSAGE'], 0), ([72], 0))
                    xerprn((['    '], 0), ([0], 0), ([' '], 0), ([72], 0))
            _p1 = 30
        if _p1 == 30:
            if LEVEL <= 0 or LEVEL == 1 and MKNTRL <= 1:
                return
            if LKNTRL > 0 and KOUNT_[0] < max(1, MAXMES):
                if LEVEL == 1:
                    xerprn(([' ***'], 0), ([-1], 0), (['JOB ABORT DUE TO UNRECOVERED ERROR.'], 0), ([72], 0))
                else:
                    xerprn(([' ***'], 0), ([-1], 0), (['JOB ABORT DUE TO FATAL ERROR.'], 0), ([72], 0))
                xersve(([' '], 0), ([' '], 0), ([' '], 0), ([-1], 0), ([0], 0), ([0], 0), (KDUMMY_, 0))
                xerhlt(([' '], 0))
            else:
                xerhlt(_MESSG)
            return
        break

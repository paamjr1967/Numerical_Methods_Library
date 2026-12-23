from .j4save import j4save

def xsetun(_IUNIT):
    """Set output file to which error messages are to be sent."""
    IUNIT = _IUNIT[0][_IUNIT[1]]
    JUNK = j4save(([3], 0), _IUNIT, ([True], 0))
    JUNK = j4save(([5], 0), ([1], 0), ([True], 0))
    return

from .j4save import j4save

def xerclr():
    """Reset current error number to zero."""
    JUNK = j4save(([1], 0), ([0], 0), ([True], 0))
    return

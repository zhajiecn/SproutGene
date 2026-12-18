"""Optional compiled recurrence with bounded cooperative cancellation chunks."""
import ctypes
from pathlib import Path
import sys

_library=None


def load_kernel():
    global _library
    if _library is None:
        name='sanger_scores'+('.dylib' if sys.platform=='darwin' else '.dll' if sys.platform=='win32' else '.so')
        _library=ctypes.CDLL(str(Path(__file__).with_name('native')/name))
        for code in ('f','d'):
            fn=getattr(_library,'sg_advance_'+code)
            fn.argtypes=[ctypes.c_char_p,ctypes.c_ubyte,ctypes.c_size_t,ctypes.c_size_t]+[ctypes.c_void_p]*6+[ctypes.c_double]*5
            fn.restype=None
    return _library


def advance(code,reference,qb,start,stop,previous,current,p):
    fn=getattr(load_kernel(),'sg_advance_'+code)
    # Arrays and row memoryviews stay alive through the synchronous C call.
    pointers=[ctypes.addressof(ctypes.c_char.from_buffer(s)) for s in (*previous,*current)]
    fn(reference,ord(qb),start,stop,*pointers,p.match,p.mismatch,p.gap_open,p.gap_extend,p.ambiguous)

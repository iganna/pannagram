"""Use linear merge for sorted word sets and two-bit flank voting."""
import ctypes as C
from pathlib import Path
from math import ceil,log2
import numpy as np
from . import fast, fast4, fast5, overlap
from .fast3 import SplitScore

lib=C.CDLL(str(Path(__file__).with_name('word_index.so')))
U=np.ctypeslib.ndpointer(dtype=np.uint64,ndim=1,flags='C_CONTIGUOUS')
I=np.ctypeslib.ndpointer(dtype=np.int32,ndim=1,flags='C_CONTIGUOUS')
lib.intersect_words.argtypes=[U,C.c_int,U,C.c_int,I,I]
lib.vote.argtypes=[C.c_char_p,C.c_int,C.c_char_p,C.c_int,C.c_int,C.c_int,C.POINTER(C.c_int)]

def intersect(u,v,*,assume_unique,return_indices):
    assert assume_unique and return_indices
    x=np.empty(min(len(u),len(v)),np.int32)
    y=np.empty_like(x)
    n=lib.intersect_words(u,len(u),v,len(v),x,y)
    return None,x[:n],y[:n]

def register(x,y,right):
    k=max(1,ceil(log2(max(len(x),len(y)))))
    if k>30 or set(x+y)-set('ACGT'):
        return overlap.register(x,y,right)
    d=C.c_int()
    if lib.vote(x.encode(),len(x),y.encode(),len(y),k,right,C.byref(d)):raise MemoryError
    return d.value

def placements(seqs):
    return fast4.placements(seqs,register)

def align(seqs):
    return fast.align(seqs,scorer=SplitScore,flanks=placements,
                      choose=fast5._choose,dense_factor=4,intersect=intersect)

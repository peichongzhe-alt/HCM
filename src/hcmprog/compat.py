"""Compatibility between releases of the scientific Python stack."""

from __future__ import annotations

import scipy.sparse as sp


def patch_sparse_arrays() -> None:
    """Give SciPy sparse arrays the ``getnnz`` method and ``A`` attribute that older scanpy releases call.

    Recent SciPy releases removed both from the sparse array classes. The patch is a no-op where they exist.
    """
    for cls in (sp.csr_array, sp.csc_array, sp.coo_array):
        if not hasattr(cls, "getnnz"):
            cls.getnnz = cls._getnnz
        if not hasattr(cls, "A"):
            cls.A = property(lambda self: self.toarray())

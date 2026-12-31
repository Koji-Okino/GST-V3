"""Enforce the per-process address space ceiling on systems with RLIMIT_AS."""

import sys

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
try:
    import resource
except ImportError:
    resource = None
if resource is not None and hasattr(resource, "RLIMIT_AS"):
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    resource.setrlimit(
        resource.RLIMIT_AS,
        (min(x for x in (soft, hard, 27_500_000_000) if x >= 0), hard),
    )

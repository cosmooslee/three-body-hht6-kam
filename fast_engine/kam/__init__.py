"""Fast engine for the HHT6 KAM pipeline.

``_fast`` is a C extension linked against the libflint that python-flint ships,
so flint must be imported (and its libraries mapped) before the extension is
loaded.  Importing it here makes that order explicit for every entry point.
"""
import flint  # noqa: F401

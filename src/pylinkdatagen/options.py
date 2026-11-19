"""Option values shared by the command line and the library.

This module imports nothing heavy, so `cli.py` can use it at startup.
"""

ABSENT_WINDOW = 10_000
"""Default of `--absent-window` and `RunConfig.absent_window`, in bp."""

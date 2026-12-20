"""Time-stamped console messages for long-running steps."""

from __future__ import annotations

import time
from typing import Callable

import pandas as pd


def make_logger() -> Callable[..., None]:
    """Return ``log(*parts)``, which prints the parts behind the seconds elapsed since this call."""
    start = time.time()

    def log(*parts) -> None:
        print(f"[{time.time() - start:7.1f}s]", *parts, flush=True)

    return log


def wide_console(width: int = 240, max_columns: int = 60, max_rows: int = 400, max_colwidth: int = 70) -> None:
    """Let pandas print the summary tables of a step without wrapping or truncating them."""
    pd.set_option("display.width", width)
    pd.set_option("display.max_columns", max_columns)
    pd.set_option("display.max_rows", max_rows)
    pd.set_option("display.max_colwidth", max_colwidth)

"""Shared logging setup for pipeline scripts."""

import logging
import sys


def setup_logging(stdout_path=None, stderr_path=None):
    """Configure the root logger and optionally redirect sys.stdout/sys.stderr.

    In Snakemake context pass stdout_path and stderr_path from snakemake.log.
    In standalone context call with no arguments to log to the terminal.

    INFO and below → stdout (or terminal stdout).
    WARNING and above → stderr (or terminal stderr).

    Returns a 'pipeline' logger; library modules should use
    logging.getLogger(__name__) and rely on propagation.
    """
    fmt = logging.Formatter(
        "%(asctime)s %(levelname)-8s %(name)s — %(message)s",
        datefmt="%Y-%m-%dT%H:%M:%S",
    )

    root = logging.getLogger()
    root.handlers.clear()
    root.setLevel(logging.DEBUG)

    if stdout_path is not None:
        sys.stdout = open(stdout_path, "w", buffering=1)
    if stderr_path is not None:
        sys.stderr = open(stderr_path, "w", buffering=1)

    info_h = logging.StreamHandler(sys.stdout)
    info_h.setLevel(logging.INFO)
    info_h.addFilter(lambda r: r.levelno < logging.WARNING)
    info_h.setFormatter(fmt)
    root.addHandler(info_h)

    warn_h = logging.StreamHandler(sys.stderr)
    warn_h.setLevel(logging.WARNING)
    warn_h.setFormatter(fmt)
    root.addHandler(warn_h)

    # gurobipy 13.x emits every console line through a Python "gurobipy" logger
    # AND writes the same text directly to sys.stdout (LogToConsole=1), causing
    # each line to appear twice. Suppress propagation so only the native stdout
    # output reaches the log file.
    logging.getLogger("gurobipy").propagate = False

    return logging.getLogger("pipeline")

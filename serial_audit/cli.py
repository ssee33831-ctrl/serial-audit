"""Audit pair selection, expression scales and incomplete exclusion logs."""
import argparse
import csv
from pathlib import Path
import sys

from . import __version__, parse_visit_log, matrix, blind, budget, rank


def visit_log(argv):
    p = argparse.ArgumentParser(prog="serial-audit visit-log", description="Aggregate local visit records.")
    p.add_argument("log_tsv", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--region")
    p.add_argument("--analysis-name")
    p.add_argument("--baseline-visit", default="T1")
    p.add_argument("--followup-visit", default="T2")
    p.add_argument("--high-response-group", default="pCR")
    p.add_argument("--low-response-group", default="non-pCR")
    options = vars(p.parse_args(argv))
    out = options.pop("out")
    result = parse_visit_log(options.pop("log_tsv"), **options)
    out.parent.mkdir(parents=True, exist_ok=True)
    result["stage_table"].to_csv(out, mode="x", sep="\t", index=False, lineterminator="\n")
    print("Wrote aggregate stage counts.")


def main(argv=None):
    args = list(sys.argv[1:] if argv is None else argv)
    actions = {"decompose": matrix.main, "bound": blind.main, "budget": budget.main,
               "interval": rank.main, "visit-log": visit_log}
    p = argparse.ArgumentParser(prog="serial-audit", description=__doc__)
    p.add_argument("--version", action="version", version=f"serial-audit {__version__}")
    p.add_argument("command", choices=actions)
    if not args:
        p.print_help()
        return 0
    cmd = p.parse_args(args[:1]).command
    try:
        actions[cmd](args[1:])
    except (ValueError, ArithmeticError, OSError, csv.Error) as error:
        p.error(str(error))
    return 0

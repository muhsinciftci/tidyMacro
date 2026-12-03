"""Every C++ file compiled into the Python extension must be free of Rcpp
and the R API (it may use only arma::, std:: and the tm_* helpers of
src/tm_platform.h). This guards the shared core against R-only code."""

import re

import pytest
from pathlib import Path

SRC = Path(__file__).resolve().parents[2] / "src"
CMAKE = Path(__file__).resolve().parents[1] / "CMakeLists.txt"
FORBIDDEN = re.compile(r"\bRcpp::|\bR::|Rprintf|REprintf|#include\s*<Rcpp|#include\s*<R_ext|R_NilValue")


def core_files():
    names = re.findall(r"\$\{TM_SRC\}/([A-Za-z0-9_]+\.cpp)", CMAKE.read_text())
    files = [SRC / n for n in names]
    headers = set()
    for f in files:
        for inc in re.findall(r'#include\s+"([^"]+)"', f.read_text()):
            if (SRC / inc).exists() and inc != "tm_platform.h":
                headers.add(SRC / inc)
    return files + sorted(headers)


def test_core_files_are_rcpp_free():
    if not (CMAKE.exists() and SRC.is_dir()):
        pytest.skip("C++ sources not available (installed-wheel test run)")
    bad = []
    for f in core_files():
        for i, line in enumerate(f.read_text().splitlines(), 1):
            code = line.split("//")[0]
            if FORBIDDEN.search(code):
                bad.append(f"{f.name}:{i}: {line.strip()}")
    assert not bad, "R-only code in the shared core:\n" + "\n".join(bad)

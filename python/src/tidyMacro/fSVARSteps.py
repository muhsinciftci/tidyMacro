"""fSVARSteps.py — Python twin of fSVARSteps() (src/fSVARSteps.cpp)."""

from __future__ import annotations

__all__ = ["fSVARSteps"]

_STEPS = (
    "Step 1: Estimate the VAR(p) and extract the residuals.",
    "Step 2: Regress the instrument on current residuals plus f leads. Save the fitted value.",
    "Step 3: F-test that lead coefficients are jointly zero. Rejection implies non-invertibility.",
    "Step 4: If invertible, apply the Stock-Watson IV procedure for IRFs and unit-variance shocks.",
    "Step 5: If non-invertible, test recoverability via the Ljung-Box test on the fitted instrument.",
    "Step 6: If recoverable, redo the IV procedure adding residual leads to the first-stage regression.",
    "Step 7: If recoverability is rejected, SVAR analysis with this instrument is not feasible.",
)


def fSVARSteps() -> None:
    """Print the proxy-SVAR invertibility checklist."""
    print("\n".join(_STEPS))

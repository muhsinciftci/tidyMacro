"""tidyMacro — structural VARs and local projections with a compiled C++ core.

Python twin of the R package tidyMacro: same function names, arguments and
results, computed by the same C++ code.
"""

from .fLagMakerMatrix import fLagMakerMatrix
from .fVAR import fVAR
from .fWoldIRF import fWoldIRF
from .fCholeskyIRF import fCholeskyIRF
from .fFEVDChol import fFEVDChol
from .fLP import fLP, fLPResult
from .fCompanionMatrix import fCompanionMatrix
from .fCheckStability import fCheckStability
from .fGetBands import fGetBands
from .fBootstrapVAR import fBootstrapVAR
from .fBootstrapChol import fBootstrapChol, fBootstrapCholCorrected
from .fBQIRF import fBQIRF
from .fMaxIRF import fMaxIRF
from .fUhligMaxShare import fUhligMaxShare
from .fUhligIRF import fUhligIRF
from .fBootstrapBQ import fBootstrapBQ
from .fBootstrapMax import fBootstrapMax, fBootstrapMaxCorrected
from .fBootstrapUhlig import fBootstrapUhlig, fBootstrapUhligCorrected
from .fOLS import fOLS
from .fGetShock import fGetShock
from .fPolyConvolve import fPolyConvolve
from .fSpectralFEVD import fSpectralFEVD
from .fGenerateVARData import fGenerateVARData
from .fAICBIC import fAICBIC
from .fVARX import fVARX
from .fHistDec import fHistDec
from .fMBBVAR import fMBBVAR
from .fBootstrapIVMBB import fBootstrapIVMBB
from .fFEVDIV import fFEVDIV
from .fHDIV import fHDIV, fBootstrapHDIV
from .fMSW import fMSW
from .fTestInvertibility import fTestInvertibility
from .fTestRecoverability import fTestRecoverability
from .fBootstrapIVInvertible import fBootstrapIVInvertible
from .fBootstrapIVRecover import fBootstrapIVRecover
from .fSVARSteps import fSVARSteps
from .fGenerateQ import fGenerateQ
from .fCheckRestrictions import fCheckRestrictions
from .fSignRestr import fSignRestr, fSignRestrResult
from .fLPIV import fLPIV, fLPIVResult
from .fNLLP import fNLLP, fNLLPResult, tidy_fNLLP, predict_fNLLP
from .fLPPanel import fLPPanel, fLPPanelResult, tidy_fLPPanel
from .fLPDID import fLPDID, is_fLPDID
from .fPlotLPDID import fPlotLPDID
from .fPlotHistDec import fPlotHistDec
from .fPlotVarDec import fPlotVarDec
from .fPlotNLLP import fPlotNLLP
from .datasets import list_datasets, load_data, data_help
from .fHDShock import fHDShock
from .fHeteroIRF import fHeteroIRF, fBootstrapHetero
from .fHeteroCV import fHeteroCV, fBootstrapHeteroCV
from .fHeteroTests import fTestHeteroCV, fTestHeteroRank
from .fIRF import fIRF
from .fPlotIRF import fPlotIRF
from .fThemeTidyMacro import fThemeTidyMacro
from .fSetTidyMacroTheme import (fSetTidyMacroTheme, scale_color_tidyMacro,
                                 scale_colour_tidyMacro, scale_fill_tidyMacro,
                                 tidyMacro_colors, tidyMacro_pal)

# Single source of truth: the version in python/pyproject.toml.
try:
    from importlib.metadata import PackageNotFoundError as _PNF, version as _version
    __version__ = _version("tidyMacro")
except _PNF:                      # running from a source tree without install
    __version__ = "0+unknown"

__all__ = [
    "fLagMakerMatrix", "fVAR", "fWoldIRF", "fCholeskyIRF", "fFEVDChol",
    "fLP", "fLPResult", "fCompanionMatrix", "fCheckStability", "fGetBands",
    "fBootstrapVAR", "fBootstrapChol", "fBootstrapCholCorrected",
    "fBQIRF", "fMaxIRF", "fUhligMaxShare", "fUhligIRF", "fBootstrapBQ",
    "fBootstrapMax", "fBootstrapMaxCorrected", "fBootstrapUhlig",
    "fBootstrapUhligCorrected", "fOLS", "fGetShock", "fPolyConvolve",
    "fSpectralFEVD", "fGenerateVARData", "fAICBIC", "fVARX", "fHistDec",
    "fMBBVAR", "fBootstrapIVMBB", "fFEVDIV", "fHDIV", "fBootstrapHDIV", "fMSW",
    "fTestInvertibility", "fTestRecoverability", "fBootstrapIVInvertible",
    "fBootstrapIVRecover", "fHeteroIRF", "fBootstrapHetero", "fHeteroCV", "fBootstrapHeteroCV", "fTestHeteroCV",
    "fTestHeteroRank", "fSVARSteps", "fGenerateQ", "fCheckRestrictions",
    "fSignRestr", "fSignRestrResult", "fLPIV", "fLPIVResult", "fNLLP",
    "fNLLPResult", "tidy_fNLLP", "predict_fNLLP", "fHDShock",
    "fLPPanel", "fLPPanelResult", "tidy_fLPPanel", "fLPDID", "is_fLPDID",
    "fPlotLPDID", "fPlotHistDec", "fPlotVarDec", "fPlotNLLP",
    "list_datasets", "load_data", "data_help",
    "fIRF", "fPlotIRF", "fThemeTidyMacro", "fSetTidyMacroTheme",
    "scale_color_tidyMacro", "scale_colour_tidyMacro", "scale_fill_tidyMacro",
    "tidyMacro_colors", "tidyMacro_pal",
]

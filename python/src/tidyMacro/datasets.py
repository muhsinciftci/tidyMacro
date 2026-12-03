"""datasets.py — the datasets of the R package (R: ``data("Gali1999")``).

    tm.list_datasets()            name, title, rows, columns of every dataset
    df = tm.load_data("Gali1999") one dataset as a pandas DataFrame
    tm.data_help("Gali1999")      its description (R: ?Gali1999)

The files in ``tidyMacro/data`` are generated from the R package by
``tools/make_py_data.R``: numbers are stored with 17 significant digits, so
the values are exactly those of R. Dates become ``datetime64`` columns,
integer columns with missing values the nullable ``Int64`` type.
"""

from __future__ import annotations

import gzip
import json
from functools import lru_cache
from importlib import resources

import pandas as pd

# pandas < 3 parses floats inexactly by default; pandas 3 parses them exactly
# and deprecates `float_precision`.
_EXACT_FLOATS = ({"float_precision": "round_trip"}
                 if int(pd.__version__.split(".")[0]) < 3 else {})

__all__ = ["list_datasets", "load_data", "data_help"]


@lru_cache(maxsize=1)
def _meta() -> dict:
    with resources.files("tidyMacro").joinpath("data/datasets.json").open(
            "r", encoding="utf-8") as fh:
        return json.load(fh)


def _check_name(name: str) -> dict:
    meta = _meta()
    if not isinstance(name, str) or name not in meta:
        raise ValueError(f"load_data: no dataset called {name!r}. Available: "
                         f"{', '.join(meta)}.")
    return meta[name]


def list_datasets() -> pd.DataFrame:
    """One row per dataset: name, title, rows, columns."""
    return pd.DataFrame([{"name": n, "title": m["title"], "rows": m["nrow"],
                          "columns": len(m["columns"])} for n, m in _meta().items()])


def load_data(name: str) -> pd.DataFrame:
    """A dataset of the package as a pandas DataFrame (a fresh copy on every
    call). The help text is in ``df.attrs["doc"]`` and ``tm.data_help(name)``."""
    m = _check_name(name)
    cols = m["columns"]
    str_cols = {c["name"]: str for c in cols if c["type"] in ("string", "date", "datetime")}
    with resources.files("tidyMacro").joinpath(f"data/{name}.csv.gz").open("rb") as fh:
        with gzip.open(fh, "rt", encoding="utf-8") as txt:
            df = pd.read_csv(txt, dtype=str_cols, keep_default_na=False, na_values=[""],
                             **_EXACT_FLOATS)
    for c in cols:
        nm, t = c["name"], c["type"]
        if t == "double":
            df[nm] = df[nm].astype("float64")
        elif t == "integer":
            df[nm] = (df[nm].astype("int64") if not df[nm].isna().any()
                      else df[nm].astype("Int64"))
        elif t == "logical":
            df[nm] = df[nm].map({"TRUE": True, "FALSE": False}).astype("boolean")
        elif t == "date":
            df[nm] = pd.to_datetime(df[nm], format="%Y-%m-%d")
        elif t == "datetime":
            df[nm] = pd.to_datetime(df[nm], format="%Y-%m-%dT%H:%M:%S").dt.tz_localize(
                c.get("tz") or "UTC")
    if len(df) != m["nrow"] or list(df.columns) != [c["name"] for c in cols]:
        raise RuntimeError(f"load_data: the file of {name!r} does not match its metadata.")
    df.attrs["title"] = m["title"]
    df.attrs["doc"] = m["doc"]
    return df


def data_help(name: str, print_it: bool = True):
    """Description of a dataset (R: ``?name``): source, columns, references.
    Printed by default; ``print_it=False`` returns the text instead."""
    doc = _check_name(name)["doc"]
    if print_it:
        print(doc)
        return None
    return doc

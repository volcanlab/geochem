"""Opt-in, context-local diagnostics. Printing is independent of collection."""

from contextlib import contextmanager
from contextvars import ContextVar
from functools import wraps
import math
import numpy as np
import pandas as pd
from typing import Any, Callable, Dict, Iterator, List, Optional, Tuple

_Record = Dict[str, Any]
_log: ContextVar[Optional[List[_Record]]] = ContextVar("geochem_log", default=None)
_call: ContextVar[Optional[_Record]] = ContextVar("geochem_call", default=None)


@contextmanager
def collect_messages() -> Iterator[List[_Record]]:
    """Collect diagnostics in the innermost active context without redirecting stdout.

    Yields:
        A new list of records with code, level, function, text and data. A
        successful table plot adds one samples record per diagram (per y
        variable for harker). Positions start at zero, independent of index.
        report=False suppresses the usual prints, not collection. Exceptions
        propagate and leave earlier messages available in the list.
    """
    records: List[_Record] = []
    token = _log.set(records)
    current = _call.set(None)
    try:
        yield records
    finally:
        _call.reset(current)
        _log.reset(token)


def _collecting(*functions: str) -> bool:
    """Do not repeat diagnostics suppressed by a higher-level diagram."""
    return _log.get() is not None and (
        not functions or (_call.get() or {}).get("function") in functions
    )


def _plain(value: Any) -> Any:
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray, pd.Index)):
        return [_plain(v) for v in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    return str(value)


def _track(function: Callable) -> Callable:
    """Keep the outer public name and the original index through nested calls."""

    @wraps(function)
    def tracked(*args: Any, **kwargs: Any) -> Any:
        if not _collecting() or _call.get() is not None:
            return function(*args, **kwargs)
        data = args[0] if args else kwargs.get("data", kwargs.get("df"))
        state = {
            "function": function.__name__,
            "data": data,
            "panels": [],
            "issues": {},
            "pending": {},
        }
        token = _call.set(state)
        try:
            result = function(*args, **kwargs)
            for panel in state["panels"]:
                _finish(state, *panel)
            return result
        finally:
            # A failed spider plot can exit before its final report.
            try:
                for text, (code, details) in state["pending"].items():
                    _notify(code, text, emit=False, **details)
            finally:
                _call.reset(token)

    return tracked


def _defer(code: str, text: str, **details: Any) -> str:
    """Associate a delayed spider message with its data before text formatting."""
    state = _call.get()
    if state is not None:
        state["pending"][text] = (code, details)
    return text


def _source_columns(
    columns: Any, *, panel: bool = False, estimates: Optional[Dict[str, str]] = None
) -> None:
    """
    Remember the actual input names before a plot computes coordinates.

    estimates has the oxide that spider uses where each of these elements is missing.
    """
    state = _call.get()
    if state is None or not isinstance(state["data"], pd.DataFrame):
        return
    if panel:
        common = state.setdefault("common", state.get("columns", []))
        columns = [*common, *columns]
    if panel or "columns" not in state:
        state["columns"] = [c for c in dict.fromkeys(columns) if c in state["data"]]
        state["estimates"] = estimates or {}


def _notify(
    code: str,
    *parts: Any,
    emit: bool = True,
    level: str = "warning",
    mask: Any = None,
    columns: Any = None,
    reason: bool = False,
    dropped: Optional[bool] = None,
    source: str = "geochem",
    deferred: Optional[str] = None,
    **details: Any,
) -> None:
    if emit:
        print(*parts)
    log = _log.get()
    if log is None:
        return
    state = _call.get()
    if state is not None:
        source = state["function"]
        if deferred is not None:
            code, extra = state["pending"].pop(deferred, (code, {}))
            details.update(extra)
            mask = details.pop("mask", mask)
            columns = details.pop("columns", columns)
            reason = details.pop("reason", reason)
    if code in {"adjustments", "no_adjustments", "note_shown", "areas", "group_modes"}:
        level = "info"
    if code in {"basalt_range", "low_quartz", "low_granitic", "charge_balance"}:
        dropped = reason if state and state["function"] != "ion_balance" else None
    if dropped is not None or code == "charge_balance":
        details["action"] = (
            None if dropped is None else ("excluded" if dropped else "plotted")
        )
    if mask is not None:
        if isinstance(mask, pd.DataFrame):
            if state is not None and code in (
                "impossible_values",
                "invalid_water",
                "zero_value",
                "zero_removed",
            ):
                for row, col in zip(*np.nonzero(mask.to_numpy(dtype=bool))):
                    state.setdefault("cells", {}).setdefault(row, []).append(
                        (mask.columns[col], code)
                    )
            columns = mask.columns[mask.any(axis=0)]
            mask = mask.any(axis=1)
        positions = np.flatnonzero(np.asarray(mask, dtype=bool)).tolist()
        details.update(positions=positions, count=len(positions))
        if (
            code == "missing_value"
            and state
            and isinstance(state["data"], pd.DataFrame)
        ):
            names = state.get("columns", [])
            subset = state["data"][names].iloc[positions]
            columns = subset.columns[subset.isna().any()]
        if reason and state is not None:
            for pos in positions:
                state["issues"].setdefault(pos, []).append(code)
    if columns is not None:
        details["columns"] = list(columns)
    log.append(
        dict(
            code=code,
            level=level,
            function=source,
            text=" ".join(map(str, parts)),
            data=_plain(details),
        )
    )


def _samples(
    valid: Any, *, xy: Any = None, panel: Any = None, values: Any = None
) -> None:
    """Save the actual selection before filtering or sorting by group."""
    state = _call.get()
    if state is None or not isinstance(state["data"], pd.DataFrame):
        return
    if state["function"] != "harker":
        if state["panels"]:
            return
        panel = None
    state["panels"].append(
        (np.asarray(valid, dtype=bool), xy, panel, values, state.get("columns", []))
    )


def _spider_causes(
    state: _Record, i: int, values: pd.DataFrame, shown: List[str]
) -> Tuple[List[Any], List[str]]:
    """
    Return the input columns that leave a spider sample out, and why.

    Args:
        i: Position of the sample.
        values: Values after the adjustments, also of the elements left out of the axis.
        shown: Elements of the axis.
    """
    row = values.iloc[i]
    estimates = state["estimates"]
    if not shown:
        shown = list(dict.fromkeys([*row.index, *estimates]))
    cells = dict(state.get("cells", {}).get(i, []))
    lacking = [name for name in shown if pd.isna(row.get(name))]
    if len(lacking) == len(shown):
        # Any other element, with a valid value, would have been enough to plot it
        every = dict.fromkeys([*row.index, *estimates])
        lacking += [name for name in every if name not in shown]
    names = {str(name): name for name in state["columns"]}
    columns, reasons = [], []
    for element in lacking:
        name, oxide = names.get(element), estimates.get(element)
        found = [(c, cells[c]) for c in (name, oxide) if c is not None and c in cells]
        if name is not None and name not in cells and element in shown:
            found.insert(0, (name, "missing_value"))
        if oxide is not None and oxide not in cells:
            amount = pd.to_numeric(state["data"][oxide].iloc[i], errors="coerce")
            if amount == 0:
                found.append((oxide, "zero_value"))
            elif name is None and element in shown:
                found.append((oxide, "missing_value"))
        for column, code in found:
            if column not in columns:
                columns.append(column)
            if code not in reasons:
                reasons.append(code)
    return columns, reasons


def _finish(
    state: _Record,
    valid: np.ndarray,
    xy: Any,
    panel: Any,
    values: Any,
    names: List[str],
) -> None:
    data = state["data"]
    outside = []
    nonfinite = {}
    valid = valid.copy()
    if xy is not None:
        ax, x, y = xy
        for series, limits in ((x, ax.get_xlim()), (y, ax.get_ylim())):
            if pd.api.types.is_numeric_dtype(series.dtype) or pd.api.types.infer_dtype(
                series, skipna=True
            ) in ("integer", "floating", "mixed-integer-float", "decimal"):
                numbers = series.to_numpy(dtype=float, na_value=np.nan)
                for pos in np.flatnonzero(np.isinf(numbers)):
                    nonfinite.setdefault(pos, []).append(series.name)
                valid &= np.isfinite(numbers)
                outside.extend(
                    np.flatnonzero(
                        valid & ((numbers < min(limits)) | (numbers > max(limits)))
                    ).tolist()
                )
    excluded = []
    if not valid.all():
        frame = data[[c for c in dict.fromkeys(names) if c in data]]
        for i in np.flatnonzero(~valid):
            reasons = list(dict.fromkeys(state["issues"].get(i, [])))
            if values is not None:
                columns, causes = _spider_causes(state, i, *values)
                excluded.append(
                    dict(
                        position=int(i),
                        index=data.index[i],
                        columns=columns,
                        reasons=reasons + causes,
                    )
                )
                continue
            row = frame.iloc[i]
            missing = [
                c for c, v in row.items() if pd.api.types.is_scalar(v) and pd.isna(v)
            ]
            if i in nonfinite:
                reasons.append("nonfinite_coordinate")
                missing.extend(nonfinite[i])
            if missing and i not in nonfinite and "missing_value" not in reasons:
                reasons.append("missing_value")
            for column, code in state.get("cells", {}).get(i, []):
                if column in names or (code == "invalid_water" and column == "CO3"):
                    if column not in missing:
                        missing.append(column)
                    if code not in reasons:
                        reasons.append(code)
            if not reasons:
                zeros = [
                    c
                    for c, v in row.items()
                    if isinstance(v, (int, float, np.number)) and v == 0
                ]
                if zeros:
                    missing = zeros
                    reasons.append("zero_value")
                else:
                    reasons.append("invalid_coordinate")
            excluded.append(
                dict(
                    position=int(i),
                    index=data.index[i],
                    columns=missing,
                    reasons=reasons,
                )
            )
    _notify(
        "samples",
        f"{valid.sum()} of {len(data)} samples plotted.",
        emit=False,
        level="info",
        panel=panel,
        total=len(data),
        plotted=np.flatnonzero(valid).tolist(),
        outside_axes=sorted(i for i in set(outside) if valid[i]),
        excluded=excluded,
    )

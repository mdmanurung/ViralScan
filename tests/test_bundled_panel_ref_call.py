"""The panel-reference script calls ``fetch_host_cdna`` as its signature allows (PLAN PANEL-REF-CACHEDIR-01)."""

import ast
import inspect
from pathlib import Path

from viralscan._internal.scripts.build_reference import fetch_host_cdna

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "build_bundled_panel_ref.py"


def test_fetch_host_cdna_call_binds_to_the_signature() -> None:
    calls = [
        n
        for n in ast.walk(ast.parse(SCRIPT.read_text()))
        if isinstance(n, ast.Call) and getattr(n.func, "id", None) == "fetch_host_cdna"
    ]
    assert calls, "the script no longer calls fetch_host_cdna"
    sig = inspect.signature(fetch_host_cdna)
    for call in calls:
        args = [object()] * len(call.args)
        kwargs = {k.arg: object() for k in call.keywords if k.arg}
        sig.bind(*args, **kwargs)  # TypeError if a keyword-only argument is passed by position

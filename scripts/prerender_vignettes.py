#!/usr/bin/env python3
"""Pre-execute ViralScan vignette notebooks offline and save sanitized outputs."""

from __future__ import annotations

import argparse
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Any

import nbformat
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]
VIGNETTES_DIR = ROOT / "docs" / "vignettes"
OFFLINE_CACHE_ENV = "VIRALSCAN_OFFLINE_CACHE"
INSTITUTIONAL_PATH_RE = re.compile(r"/(?:exports|home|lustre|gpfs)/")
URL_RE = re.compile(r"https?://\S+")
ANSI_RE = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")
TMP_DIR_RE = re.compile(r"/tmp/tmp[A-Za-z0-9_]+")
MEMORY_ADDR_RE = re.compile(r" at 0x[0-9a-fA-F]+>")


def _scrub_text(
    text: str,
    *,
    home_dir: Path,
    work_dir: Path,
    repo_root: Path,
) -> str:
    cleaned = ANSI_RE.sub("", text)
    cleaned = cleaned.replace(str(home_dir), "~")
    cleaned = cleaned.replace(str(work_dir), "/tmp/viralscan_demo")
    cleaned = cleaned.replace(str(repo_root), ".")
    cleaned = re.sub(
        r"/exports/[^\"'\s)]+/conda/envs/[^/\"'\s)]+",
        "/opt/conda/envs/viralscan",
        cleaned,
    )
    cleaned = re.sub(r"/exports/[^\"'\s)]+/tools/tchem_0\.1\.0", "/opt/tchem", cleaned)
    cleaned = re.sub(
        r"/exports/[^\"'\s)]+/tools/tchem_whitelists",
        "/opt/tchem/whitelists",
        cleaned,
    )
    cleaned = TMP_DIR_RE.sub("/tmp/viralscan_demo", cleaned)
    cleaned = MEMORY_ADDR_RE.sub(">", cleaned)
    return cleaned


def _scrub_outputs(
    outputs: list[Any],
    *,
    home_dir: Path,
    work_dir: Path,
    repo_root: Path,
) -> list[Any]:
    def walk(obj: Any) -> Any:
        if isinstance(obj, str):
            return _scrub_text(obj, home_dir=home_dir, work_dir=work_dir, repo_root=repo_root)
        if isinstance(obj, list):
            return [walk(item) for item in obj]
        if isinstance(obj, dict):
            return {k: walk(v) for k, v in obj.items()}
        return obj

    return [nbformat.from_dict(walk(out)) for out in outputs]


def _prepare_home(home_dir: Path, data_cache: Path | None) -> None:
    cache_root = home_dir / ".cache" / "viralscan"
    target_data = cache_root / "data"
    if data_cache is not None and data_cache.is_dir() and not target_data.exists():
        cache_root.mkdir(parents=True, exist_ok=True)
        shutil.copytree(data_cache, target_data)
    vignettes_cache = cache_root / "vignettes"
    if vignettes_cache.exists():
        shutil.rmtree(vignettes_cache)


def _prepare_bin(bin_dir: Path) -> None:
    bin_dir.mkdir(parents=True, exist_ok=True)
    exe = bin_dir / "viralscan"
    exe.write_text(
        f"#!{sys.executable}\n"
        "from viralscan._internal.menu import main\n"
        "if __name__ == '__main__':\n"
        "    raise SystemExit(main())\n",
        encoding="utf-8",
    )
    exe.chmod(0o755)


def _prepare_site(site_dir: Path) -> None:
    site_dir.mkdir(parents=True, exist_ok=True)
    (site_dir / "sitecustomize.py").write_text(
        "try:\n"
        "    import IPython.core.pylabtools as _pt\n"
        "    if not hasattr(_pt, 'backend2gui'):\n"
        "        _pt.backend2gui = {'agg': None, 'module://matplotlib_inline.backend_inline': None}\n"
        "except Exception:\n"
        "    pass\n"
        "try:\n"
        "    import matplotlib\n"
        "    import matplotlib.pyplot as _plt\n"
        "    matplotlib.rcParams['savefig.dpi'] = 300\n"
        "    _orig_show = _plt.show\n"
        "    def _checked_show(*args, **kwargs):\n"
        "        from viralscan._internal.figure_style import clipped_text\n"
        "        for _fnum in _plt.get_fignums():\n"
        "            _fig = _plt.figure(_fnum)\n"
        "            _fig.set_dpi(300)\n"
        "            _bad = clipped_text(_fig)\n"
        "            if _bad:\n"
        "                raise RuntimeError(f'Figure text clipped off canvas: {_bad}')\n"
        "        return _orig_show(*args, **kwargs)\n"
        "    _plt.show = _checked_show\n"
        "except Exception:\n"
        "    pass\n",
        encoding="utf-8",
    )


def prerender_notebook(
    path: Path,
    *,
    home_dir: Path,
    bin_dir: Path,
    site_dir: Path,
    repo_root: Path = ROOT,
    timeout: int = 600,
) -> None:
    nb = nbformat.read(path, as_version=4)
    work_dir = Path(tempfile.gettempdir()) / "vs_vignette_exec" / path.stem
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["HOME"] = str(home_dir)
    env["MPLBACKEND"] = "module://matplotlib_inline.backend_inline"
    env["PYTHONHASHSEED"] = "0"
    env["VS_PRERENDER_OFFLINE"] = "1"
    env["TERM"] = "dumb"
    src_dir = str(repo_root / "src")
    prev_pp = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{site_dir}:{src_dir}:{prev_pp}" if prev_pp else f"{site_dir}:{src_dir}"
    prev_path = env.get("PATH", "")
    env["PATH"] = f"{bin_dir}:{prev_path}" if prev_path else str(bin_dir)

    old_env = {
        k: os.environ.get(k)
        for k in (
            "HOME",
            "MPLBACKEND",
            "PYTHONHASHSEED",
            "VS_PRERENDER_OFFLINE",
            "TERM",
            "PYTHONPATH",
            "PATH",
        )
    }
    os.environ.update(env)
    try:
        client = NotebookClient(
            nb,
            timeout=timeout,
            kernel_name="python3",
            resources={"metadata": {"path": str(work_dir)}},
        )
        client.execute()
    finally:
        for key, val in old_env.items():
            if val is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = val

    for cell in nb.cells:
        meta = dict(cell.get("metadata", {}))
        meta.pop("execution", None)
        meta.pop("scrolled", None)
        cell["metadata"] = meta
        if cell.get("cell_type") == "code" and cell.get("outputs"):
            cell["outputs"] = _scrub_outputs(
                cell["outputs"],
                home_dir=home_dir,
                work_dir=work_dir,
                repo_root=repo_root,
            )

    nb.metadata.pop("widgets", None)
    nb.metadata["language_info"] = {"name": "python", "pygments_lexer": "python3"}
    rendered = nbformat.writes(nb)
    no_urls = URL_RE.sub("", rendered)
    match = INSTITUTIONAL_PATH_RE.search(no_urls)
    if match:
        raise RuntimeError(
            f"{path.name}: institutional path leaked into output: {match.group(0)!r}"
        )

    path.write_text(rendered + ("" if rendered.endswith("\n") else "\n"), encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "notebooks",
        nargs="*",
        type=Path,
        help="Optional notebook paths (defaults to all docs/vignettes/*.ipynb).",
    )
    parser.add_argument("--timeout", type=int, default=600)
    parser.add_argument(
        "--offline-cache",
        type=Path,
        default=None,
        help=(
            "Optional offline ViralScan data-cache directory (falls back to "
            f"${OFFLINE_CACHE_ENV} when set)."
        ),
    )
    args = parser.parse_args()

    notebooks = sorted(args.notebooks) if args.notebooks else sorted(VIGNETTES_DIR.glob("*.ipynb"))
    home_dir = Path(tempfile.gettempdir()) / "vs_vignette_home"
    if home_dir.exists():
        shutil.rmtree(home_dir)
    home_dir.mkdir(parents=True, exist_ok=True)
    env_cache = os.environ.get(OFFLINE_CACHE_ENV)
    offline_cache = args.offline_cache or (Path(env_cache) if env_cache else None)
    _prepare_home(home_dir, offline_cache if offline_cache and offline_cache.is_dir() else None)
    bin_dir = Path(tempfile.gettempdir()) / "vs_vignette_bin"
    _prepare_bin(bin_dir)
    site_dir = Path(tempfile.gettempdir()) / "vs_vignette_site"
    _prepare_site(site_dir)

    for nb_path in notebooks:
        resolved = nb_path if nb_path.is_absolute() else (ROOT / nb_path)
        print(f"Pre-rendering {resolved.name}...", flush=True)
        prerender_notebook(
            resolved,
            home_dir=home_dir,
            bin_dir=bin_dir,
            site_dir=site_dir,
            timeout=args.timeout,
        )
    print(f"Pre-rendered {len(notebooks)} notebooks cleanly.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

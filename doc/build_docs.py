#!/usr/bin/env python
"""Build the HTML documentation locally and optionally open it in the browser

    pixi run build-docs           # build in doc/_build/html
    pixi run build-docs --open    # build, then open it in the browser
    pixi run build-docs --clean   # rebuild from scratch

Without pixi: `pip install -e ".[doc]"`, then `python doc/build_docs.py --open`.
"""

import argparse
import importlib.util
import shutil
import subprocess
import sys
import webbrowser
from pathlib import Path

DOC_DIR: Path = Path(__file__).resolve().parent
BUILD_DIR: Path = DOC_DIR / "_build"
HTML_DIR: Path = BUILD_DIR / "html"
DOCTREES_DIR: Path = BUILD_DIR / "doctrees"
REQUIRED_MODULES: tuple[str, ...] = ("sphinx", "myst_parser", "larixite")


def missing_modules() -> list[str]:
    """Required modules that are not installed"""
    return [name for name in REQUIRED_MODULES if importlib.util.find_spec(name) is None]


def build(clean: bool = False, strict: bool = False) -> int:
    """Run sphinx-build and return its exit code"""
    if clean:
        for outdir in (HTML_DIR, DOCTREES_DIR):
            shutil.rmtree(outdir, ignore_errors=True)
    cmd = [sys.executable, "-m", "sphinx", "-b", "html", "-d", str(DOCTREES_DIR)]
    if strict:
        cmd += ["-W", "--keep-going"]
    return subprocess.run([*cmd, str(DOC_DIR), str(HTML_DIR)], check=False).returncode


def main() -> int:
    parser = argparse.ArgumentParser(description="Build the HTML documentation of larixite")
    parser.add_argument("--open", action="store_true", help="open the documentation in the browser")
    parser.add_argument("--clean", action="store_true", help="remove the previous build first")
    parser.add_argument("--strict", action="store_true", help="fail if there are warnings")
    args = parser.parse_args()

    missing = missing_modules()
    if missing:
        print(f"missing modules: {', '.join(missing)} -> pip install -e \".[doc]\"", file=sys.stderr)
        return 1
    code = build(clean=args.clean, strict=args.strict)
    if code != 0:
        print(f"the build failed (exit code {code})", file=sys.stderr)
        return code
    index = HTML_DIR / "index.html"
    print(f"documentation: {index}")
    if args.open and not webbrowser.open(index.as_uri()):
        print(f"no browser found, open {index.as_uri()}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())

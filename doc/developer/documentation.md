# Building the documentation

The documentation is in the directory `doc`, in reStructuredText or Markdown, and it is built with
[Sphinx](https://www.sphinx-doc.org). To build it and open it in the browser with
[pixi](https://pixi.sh):

```bash
pixi run build-docs --open
```

If you do not have pixi, install it with `curl -fsSL https://pixi.sh/install.sh | bash` (Linux, macOS) or
`winget install prefix-dev.pixi` (Windows), then open a new terminal.

Without pixi:

```bash
pip install -e ".[doc]"
python doc/build_docs.py --open
```

The result is in `doc/_build/html`. Add `--clean` to rebuild all the pages, and `--strict` to fail if there is a warning,
for example a broken link.

The pages [Contributing](contributing.md) and [FDMNES input parameters](fdmnes_inputs.md) are read from
`CONTRIBUTING.md` and `larixite/fdmnes/FDMNES_INPUTS.md`: edit those files, not the ones in `doc/developer`. The list is in
`REPO_PAGES`, in `doc/conf.py`.

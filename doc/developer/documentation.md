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

**The documentation reuses the `.md` and `.rst` files that already exist, it does not recreate them.** Before writing a
page, look for a file to include. Edit these files, not the pages of the documentation:

- `CONTRIBUTING.md`, `AI_POLICY.md`, `CHANGELOG.md` and `larixite/fdmnes/FDMNES_INPUTS.md` are read as whole pages of this
  guide. The list is in `REPO_PAGES`, in `doc/conf.py`.
- The home page, the installation and the instructions to run the web application locally include sections of
  `README.md`. They are found by their titles: if you change a title there, change it also in the `include` directives.
  Links in `README.md` must be complete (`https://...`), so that they work also on PyPI.

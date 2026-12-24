# Installation

You do not need to install anything to use the public [web application](webapp.md).

## With pip

Larixite requires Python 3.11 or later. Install it from PyPI:

```bash
pip install larixite
```

or download the [source code](https://github.com/xraypy/larixite), unpack it and run in its directory:

```bash
pip install .
```

## With pixi

[Pixi](https://pixi.sh) creates a complete environment, with larixite, the web application and JupyterLab.

If you do not have pixi, install it with `curl -fsSL https://pixi.sh/install.sh | bash` (Linux, macOS) or
`winget install prefix-dev.pixi` (Windows), then open a new terminal.

Download the source code with git and, in its directory, run one of these commands:

```bash
pixi run lab      # JupyterLab, with the example notebooks
pixi run web      # the web application
pixi shell        # a shell with larixite, to use it as a library
```

The first command also installs the environment, in `~/.local/pixi`.

To modify larixite, see the [developer guide](../developer/index.md).

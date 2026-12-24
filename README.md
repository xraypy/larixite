# Larixite

Crystal structures and clusters of atoms for X-ray absorption spectroscopy.

The main purpose of larixite is to provide a Python package for using
crystallographic data or calculated clusters of atoms to generate inputs for
X-ray absorption spectroscopy and other scientific disciplines that use
non-crystalline clusters of atoms.

This project includes:

1. an sqlite3 database of structures from the [American Mineralogical
   Crystal Structure Database](https://rruff.geo.arizona.edu/AMS/amcsd.php) (AMCSD)
2. Python code to convert structures from the AMCSD database, other CIF files,
   or XYZ coordinates into atomic clusters for XAS calculations with FEFF,
   FDMNES, and other XAS calculation tools.
3. A basic web application to guide those conversions. See [Larixite Web App](https://millenia.cars.aps.anl.gov/larixite).


## Installation

### With pip

Larixite requires Python 3.11 or later. Install it from PyPI:

```bash
pip install larixite
```

or download the [source code](https://github.com/xraypy/larixite), unpack it and run in its directory:

```bash
pip install .
```

### With pixi

[Pixi](https://pixi.sh) creates a complete environment, with larixite, its web application and JupyterLab.

If you do not have pixi, install it with `curl -fsSL https://pixi.sh/install.sh | bash` (Linux, macOS) or
`winget install prefix-dev.pixi` (Windows), then open a new terminal.

Download the source code with git and, in its directory, run one of these commands:

```bash
pixi run lab      # JupyterLab, with the example notebooks
pixi run web      # the web application
pixi shell        # a shell with larixite, to use it as a library
```

The first command also installs the environment. It is stored in `~/.local/pixi`, not in the directory of larixite. To
develop larixite, use the `dev` environment, see
[CONTRIBUTING.md](https://github.com/xraypy/larixite/blob/main/CONTRIBUTING.md).


## Web application

The [Larixite Web App](https://millenia.cars.aps.anl.gov/larixite) can also be run locally, for debugging or for local
deployment. With [pixi](https://pixi.sh), in the directory of the source code:

```bash
pixi run web
```

If you do not have pixi, install it with `curl -fsSL https://pixi.sh/install.sh | bash` (Linux, macOS) or
`winget install prefix-dev.pixi` (Windows), then open a new terminal.

With pip, install the extra web dependencies (essentially only Flask is needed) and run the script `run_local.py`:

```bash
pip install ".[web]"
python run_local.py
```

Then open <http://127.0.0.1:11564/> in your browser. Press `Ctrl+C` in the terminal to stop the application.


## Status

Larixite has been in rapid development, but is also a spin-off from code that
has been in [Xraylarch](https://xraypy.github.io/xraylarch/) for many years.  That is, while many parts of the code
are moving rapidly, much of the code is reasonably stable.

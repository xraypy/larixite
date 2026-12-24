# larixite for AI agents

larixite converts crystal structures and clusters of atoms (CIF, XYZ, pymatgen objects, AMCSD database) into inputs for
X-ray absorption spectroscopy (XAS) calculations with FDMNES and FEFF. It does not run the calculations itself, except
for submitting FDMNES jobs to SLURM. It is a Python library (>= 3.11): use it directly from Python, there is no command line.

Read [AI_POLICY.md](AI_POLICY.md) before contributing: a human must understand, check and submit every change, the use of
AI must be disclosed in the pull request, and an agent must not open pull requests or write to the developers on its own.

## Workflow with the developer

This is the proposed protocol to develop larixite with a generative AI agent. The developer decides, and the agent does not
go to the next step without their approval:

1. The developer and the agent discuss the design. The agent is free to propose alternative approaches, in particular to
   improve the performance (speed, efficiency, etc.). It does not write code yet.
2. The developer approves the final design.
3. They discuss the roadmap: the implementation steps, and how to test each one.
4. The developer approves the roadmap.
5. The agent writes the code of one step only, and runs the automatic tests.
6. The developer checks the code and runs manual tests, on real data and real workflows.
7. If something is not right, they repeat the steps above as needed, from the design if it has to change.
8. When the developer is satisfied, the step is committed. The agent never commits before.
9. They move to the next step of the roadmap, from point 5.
10. Before the pull request, the whole code is reviewed at least by the agent in a fresh session, which does not know the
    previous discussion. A review by a different model, by another developer, or by both is recommended, if available.

Alternative approaches and optimizations are proposed only during the design (point 1), not during the implementation: the
agent implements what was approved. If the approved design does not work, the agent stops and explains why (point 7).

A developer who prefers another way of working can follow it, but must describe it in detail in the AI disclosure of the
pull request.

## Where things are

| Path | Content |
|---|---|
| `larixite/struct/` | `get_structure()` and the other readers (`__init__.py`), `XasStructure` (`xas.py`), its CIF and XYZ versions, coordination environment (`analyze.py`), 3D view (`visualize.py`) |
| `larixite/fdmnes/input.py` | `FdmnesXasInput`: generates, writes, submits and restores the FDMNES jobs |
| `larixite/fdmnes/params.py` | The parameters: names, defaults, FDMNES keyword of each one (`KEYWORDS`) |
| `larixite/fdmnes/models.py` | Parameters with several values: `Atom`, `AtomConf`, `Polarization`, `Screening` |
| `larixite/fdmnes/cards.py` | Cards of an input file and their rendering |
| `larixite/fdmnes/FDMNES_INPUTS.md` | Reference of all the FDMNES keywords, with defaults and Fortran source lines (version 2025-07-15) |
| `larixite/cif_cluster.py` | FEFF inputs from a CIF: `cif2feffinp()` |
| `larixite/amcsd.py` | AMCSD database: `get_amcsd()`, `find_cifs()`, `get_cif()` |
| `larixite/webapp/` | Flask web application, run locally with `python run_local.py` |
| `larixite/struct2xas.py` | **Deprecated**, to be removed: do not use or extend it, nor the files named `*_to_remove*` |
| `examples/fdmnes_xas_workflow.ipynb` | Full FDMNES workflow, the best source of examples |
| `doc/` | Sphinx documentation, built with `pixi run build-docs`. It reuses the `.md` files of the repository, do not copy their text |
| `CHANGELOG.md` | What changed, with the reasons of the API changes |

## Usage

The examples run from the root of the repository.

```python
from larixite.struct import get_structure
from larixite.fdmnes import FdmnesXasInput

xs = get_structure("tests/structs/ZnO_mp-2133.cif", absorber="Zn")
xs.show_unique_sites()          # prints the inequivalent sites
sites = xs.get_unique_sites()   # the same, as an object

f = FdmnesXasInput(xs, absorber="Zn", edge="K", radius=5, fileout_prefix="ZnO")
f.quadrupole = True             # parameters are attributes, checked when they are set
f.scf = True
f.extra = "Lmax\n 3"            # any other FDMNES card, as free text
params = f.get_params()         # all the parameters: value, default, description
text = f.get_input()            # text of the input, nothing is written
```

Write a job and restore it. `write_input()` creates a new directory with the input, the structure and the parameters:

```python
import tempfile

jobdir = f.write_input(outdir=tempfile.mkdtemp())
g = FdmnesXasInput.from_yaml(jobdir / "ZnO_params.yaml")
```

Without `outdir`, the jobs are written in `~/.larixite/fdmnes`. `write_sbatch()` and `run_sbatch()` prepare and submit
the SLURM job: submit only when the user asks for it.

Modify a structure (the original is not changed):

```python
def substitute(struct):
    struct.replace(0, "Mn")

doped = xs.modify("Mn on site 0", substitute, label_suffix="Mn", absorber="Mn")
fmn = FdmnesXasInput(doped, absorber="Mn")
```

FEFF input, from the name or the text of a CIF file:

```python
from larixite import cif2feffinp

feffinp = cif2feffinp("tests/structs/ZnO_mp-2133.cif", absorber="Zn", edge="K", cluster_size=6.0)
```

## Rules to know

- **Parameters**: `None` = card not written (FDMNES decides), `False` = off, `True` or a value = written. Unknown names
  and wrong values give an error. The `params` dictionary and the input templates of the older versions were removed.
- **Defaults** are those of larixite, not always those of FDMNES: for example `green=True` (multiple scattering),
  `radius=7`, `gamma_max=8`.
- **`extra`** refuses the cards already managed by an attribute, also with their other FDMNES names.
- **`optimize=True`** chooses only the parameters left at `None`.
- **Structure type**: `struct_type` is `crystal`, `cif` or `molecule`.
- **Absorber**: an element at the creation. Later also a single site, `f.absorber = 1` (`iunique` in the table of the
  sites) or `f.absorber = Atom(istruct=16)`. Indexes start from 0.
- **`show_*()`** prints and returns `None`, **`get_*()`** returns an object: use `get_*()` in the scripts.
- **Partial occupancy** in clusters (`molecule`): the sites are filled randomly with a fixed composition and a `seed`
  (default 0). To average over the configurations, use several seeds.
- **FDMNES version**: the keywords change with the version. `spgr_atom` stops FDMNES 2025-07-15, which does not know it.
  FDMNES can exit with code 0 also after an error: look for `fdmnes_error.txt`.

## Development

```bash
curl -fsSL https://pixi.sh/install.sh | bash      # install pixi, only if it is missing
pixi shell -e dev                                 # or, without pixi: pip install -e ".[dev,web]"
python -m pytest -n auto                          # all the tests
python -m pytest tests/test_fdmnes_params.py      # one file
ruff check larixite tests
mypy larixite
```

`ruff` and `mypy` already report errors in the older code: do not add new ones, and do not fix the others in an unrelated change.

- Use type hints everywhere, and pydantic models for new data structures.
- Add tests in `tests/`, with the structures of `tests/structs/`, and write only in temporary directories.
- `tests/data/fdmnes_reference.json` is the reference of the generated inputs: **do not regenerate it**. Declare an
  intended change in `tests/fdmnes_reference.py`.
- A new FDMNES parameter needs: the attribute in `FdmnesParams`, its keyword in `KEYWORDS` and the other names of the
  card in `ALIASES`, the card in the right section of `input.py`, and a test. Check the syntax in `FDMNES_INPUTS.md`.
- The jobs must be restored exactly by `from_yaml()`, without the source file. Do not write absolute paths in their files.
- The absorber is identified by a tag on its site (`ABSORBER_TAG`), because the indexes change when the structure is
  modified. Never choose another atom silently: raise an error.
- The dependencies are in `pyproject.toml`, and `pixi.toml` takes them from there. After a change run `pixi lock`.
- Do not edit `larixite/version.py`: it is written by `setuptools_scm`.
- Report the changes in `CHANGELOG.md`, under the version not released yet. Versions are `YYYY.MAJOR.MINOR`, where MAJOR
  is a change of the API.

# Changelog

Notable changes to this project will be documented in this file. The GitHub
Release Notes will also be useful.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

The versioning scheme followed is `YYYY.MAJOR.MINOR`:

- `YYYY`: year of release
- `MAJOR`: major feature (= change in API, no backward compatibility)
- `MINOR`: minor feature (= bug fixes, minor changes not affecting the API, backward compatible)

## [2027.1.0 - not released yet]

### General

    - Added a `pixi` workspace (`pixi.toml`) with two environments: `default` to use larixite (library, web application, JupyterLab) and `dev` with the development tools. The environments are detached: they are stored in `~/.local/pixi`, not in the project directory. The installation with `pip` does not change
    - Documentation: added a user guide (installation, how to use the web application) and a developer guide (contributing, AI policy, FDMNES input parameters, changelog). They reuse `README.md` and the other `.md` files of the repository. `doc/build_docs.py --open`, or `pixi run build-docs --open`, builds it locally; `myst-parser` added to the `doc` optional dependencies
    - Added a proposed workflow for developing with a generative AI agent (`AGENTS.md`), with a note in `CONTRIBUTING.md`, `AI_POLICY.md` and the pull request template
    - Removed `crystal-toolkit` from the `jupyter` optional dependencies: the 3D visualization uses only `py3Dmol`. JupyterLab >= 4 is now required there (was 3)

### `fdmnes`

    - Added `get_params()`: the parameters shown by `show_params()` as an object, each with its value, default, description and the value used in the input; `changed()` gives those different from the default. `show_params()` shows also the used value if it is different (e.g. chosen by `optimize`, or not written without SCF)

### `struct`

    - Added `get_unique_sites()` to `XasStructure` and `FdmnesXasInput`: the sites shown by `show_unique_sites()` as an object, with all the indexes, elements and occupancies. The columns of the printed table are aligned

## [2026.2.0 - not released yet]

### General

    - Python >= 3.11 is now required (was >= 3.9); CI tests run on 3.11 to 3.14
    - Added `pydantic` as explicit dependency (already installed by `emmet-core`)
    - Added `ipython` as explicit dependency: `py3Dmol` needs it for the 3D visualization
    - Added a `pre-commit` configuration (ruff, mypy) and extended the `dev` optional dependencies

### `fdmnes`

    - Split `fdmnes.py` into a `fdmnes` package (`fdmnes/input.py`) with refactored input handling; `FdmnesXasInput` and `struct2fdmnes` remain importable from `larixite.fdmnes` as before
    - Direct `Cif_file` structure type support: a CIF can now be passed straight to FDMNES instead of only an expanded `Crystal` description
    - Added convolution parameters (`E_cut`, `Dec`, `Ecent`, `Elarg`, `Gamma_hole`, `Gamma_max`, `Gaussian`, `Estart`) and automatic `Conv_out` section in the generated input
    - The parameters of `FdmnesXasInput` are set only with its attributes, at the creation or later, one for each FDMNES card (new: `quadrupole`, `relativism`, `spinorbit`, `tddft`, `density`, `convolution`, ...): `None` = not written, `False` = off, `True` or a value = written. Wrong values and unknown names give an error immediately; `show_params()` lists them all. The `params` dictionary and `FDMNES_DEFAULT_PARAMS` are **removed** (`DeprecationError`)
    - `FdmnesXasInput` is a pydantic model: only `structpath` and `absorber` can be given without their name
    - `FdmnesXasInput.absorber` can be changed later: an element (`f.absorber = "Fe"`, `Z_absorber`) or a single site (`Absorber`; its element and position are printed): `f.absorber = 1` is the inequivalent site `iunique` of `show_unique_sites()`, `f.absorber = Atom(istruct=16)` an atom of the pymatgen structure, and `isite` chooses the element when several share the site (`Atom(iunique=0, isite=1)`). `f.absorber` always gives the element. At the creation only an element is accepted, **not the atomic number anymore**
    - Added `FdmnesXasInput.extra`: text with other FDMNES cards (e.g. `Lmax`), written as it is before the structure and stored in the YAML. A card already written by larixite is refused, also with the other names accepted by FDMNES (e.g. `Rayon` for `Radius`)
    - Added polarized calculations: `polarize=True` (all the independent polarizations) or a list of `Polarization` (linear or circular, wave vector, weight). The directions are given along the lattice ([uvw], default) or in cartesian coordinates, and converted to the FDMNES axes
    - Added the screening of the core hole: `screening=0.5` or `Screening(orbital="4p", charge=0.5)`
    - Added the electron configuration of the atoms: `atom_conf`, a list of `AtomConf` (atoms by element, `iunique` or `Atom(...)`, electrons of the valence orbitals, optional expansion of the orbitals with `dilate`), and `charge_free` for a cell or molecule that is not neutral
    - `show_unique_sites()` shows all the equivalent atoms (`istruct`), the elements sharing a site (`isite`) and the total occupancy of the absorber; it is also available from `FdmnesXasInput`
    - `optimize` chooses only the parameters left at `None`: those given by the user are kept (e.g. `scf=False`, `vmax`)
    - The edge is corrected to the FDMNES spelling (e.g. `L2,3` -> `L23`) with an info message
    - A parameter without its main card (e.g. `nself` without SCF) gives a warning
    - Added `run_sbatch()` to submit jobs via `sbatch --parsable` and track status in `status.yaml`
    - Added `dump_params()` / `from_yaml()` to store and restore a `FdmnesXasInput` configuration as YAML; `from_yaml()` warns if the restored input differs from the one of the job
    - Extended `write_sbatch()` with `nnodes`, `mem_per_cpu`, `walltime`, `constraint`, `partition` options (default `ncpus` raised from 8 to 12)
    - Removed the `get_vmax()`/`get_rself()` helper methods; `vmax`/`rself` are now rendered directly from their attribute values (also fixes `Vmax` previously always being written as `-6` regardless of the value set)
    - `write_input()` stores the structure used as pymatgen JSON (`{fileout_prefix}_struct.json`) and `from_yaml()` restores it from there, with its absorber site and modifications, without reading the source file. For `struct_type="molecule"` with partially occupied sites, the cluster used is stored too (`{fileout_prefix}_cluster.json`) and restored
    - `write_input()` writes a `provenance.yaml` record in the job directory: source structure file and its sha256, structure used, modifications, larixite version
    - The job files do not contain absolute paths anymore: the source structure file is written relative to the job directory (`structure_path` in `provenance.yaml`, `structpath` in the parameters YAML); if it is outside the project (more than three levels above), `structure_path` is null and `structpath` only the file name. `outdir` is not written: `from_yaml()` uses the directory that contains the job. YAML files with absolute paths can still be restored
    - `struct_type="cif"` with a modified structure: a new CIF file (`{fileout_prefix}_struct.cif`) is written instead of copying the source one
    - Added `FdmnesXasInput.seed` (default 0): seed of the random filling of the partially occupied sites with `struct_type="molecule"` (see `XasStructure.build_cluster()`). The same seed gives the same input; to average over the configurations, use several seeds
    - Added `absorber_site_only` option (`struct_type="crystal"` only): calculate only the inequivalent site of the absorber atom (`Absorber`) instead of all sites of the absorbing element (`Z_absorber`)
    - Fractional coordinates in the `Crystal` list are wrapped into [0, 1) as FDMNES does
    - `FdmnesXasInput` raises a `ValueError` if `absorber` differs from the absorber of the given `XasStructure`
    - The input file is not based on a template anymore: only the active cards are written, grouped in sections, without disabled cards and their values. `tmplpath` and `get_input(template=...)` are **removed** (`DeprecationError`); the SLURM template is not affected
    - Without SCF, `N_self` and `P_self` (no effect) and `R_self` (unless given by the user) are not written
    - `examples/fdmnes_xas_workflow.ipynb` rewritten: full workflow, structure modifications and Mn-doped ZnO supercell

### `struct`

    - Migration of coordination environment analysis and visualization from `struct2xas` into separate modules `analyze` and `visualize` (new `py3Dmol`-based 3D visualization, new `pyproject.toml` dependency)
    - Added `XasStructure.modify()` to modify a structure with a function or a pymatgen Transformation, recording a note in `modifications`; `is_modified()` compares the structure with its source file
    - Added `get_structure_from_pmg()` to get a `XasStructure` from a pymatgen `Structure` or `Molecule`, and `read_pmg_structure()` to read a CIF/XYZ file into a pymatgen object
    - `XasStructureCif.space_group` gives the setting in which the structure is described; added `space_group_setting` (None if the cell is not in a setting of its space group). `spglib` added as explicit dependency (already installed by `pymatgen`)
    - `XasStructure.build_cluster()` fills the partially occupied sites with the average composition of the crystal: the number of atoms of each element on the equivalent sites is fixed (one of the two closest integers if needed) and only their positions are random, given by `seed`. Added `XasStructure.seed` and `has_partial_occupancy`
    - The absorber atom is identified by a site property, so it is followed when the structure is modified (sites reordered, removed, substituted or copied in a supercell); added `absorber_unique_idx`

### Bug fixes

    - Fix `FdmnesXasInput(optimize=True)` not actually enabling `SCF` in the generated input despite logging "SCF enabled" (regression introduced during the `fdmnes` refactor, caught before release; affects the web app's FDMNES "optimize" option)
    - Fix `get_amcsd()` failing at each call after a bad download of the AMCSD database: the downloaded file is checked before it is stored, otherwise the next source is tried, then the database shipped with larixite is used. An invalid file already stored is replaced (kept as `amcsd_cif2.db.invalid`)
    - Fix FDMNES parameters leaking between `FdmnesXasInput` objects: the default parameters were shared (and modified) by all the inputs created without `params`
    - Fix the values of disabled FDMNES cards left in the input file: FDMNES stopped with an error (e.g. `vmax` set after the creation of the input) or read them as values of another card (e.g. `gaussian` read as `Ecent`)
    - Fix `Convolution` disabled in FDMNES inputs: the convolution was still performed because `Conv_out` was always written
    - Fix the space group in FDMNES inputs with `struct_type="crystal"`: the first setting was always written (e.g. `227:1`), even for coordinates in another one (e.g. origin choice 2 of the spinels, now `227:2`). If the cell is not in a setting of its space group (e.g. undoped supercell, shifted origin), all the atoms are written with `P1`. FDMNES refused many of these inputs, but **the results of the others are wrong** (e.g. doped supercells: Mn in ZnO had 3 O neighbours instead of 4)
    - Fix the occupancies of partially occupied sites in FDMNES inputs with `struct_type="crystal"`: all the elements of a site had the occupancy of the absorber (or 1). **Results on such structures may change**; partial occupancy is treated by FDMNES
    - Fix the sites with several oxidation states of an element (e.g. Fe2+ and Fe3+ in Fe3O4) in FDMNES inputs with `struct_type="crystal"`: one atom with the total occupancy is written. They were separate atoms and FDMNES ignored the second one, leaving the site partially empty. **Results on such structures change**
    - Fix the clusters (`struct_type="molecule"`) of crystals with partially occupied sites (#5): the vacancies were ignored (e.g. a site with only Fe at 0.93 was always full), the composition was not the average one and the cluster changed at each call. **Results on such structures change**
    - `XasStructure.get_occupancy()` returns the actual occupancy also for sites with a single element or without the requested one (was always 1)
    - Web application: fix the FDMNES zip file always written with `Green`, also if not selected (the input shown in the page was correct). **The calculations from such zip files are not those requested**
    - Web application: fix the address of the FEFF zip file failing for the uploaded CIF files, and show the link to the zip file also for them (it was only for the AMCSD entries)
    - Web application: fix `fdmfile.txt` of the uploaded CIF files, it had not the name of the input shown in the page
    - Fix `struct2fdmnes()` failing when the structure is given as a `Path`
    - Restore `from larixite.fdmnes import logger`, broken by the module split (used in `examples/fdmnes_xas_workflow.ipynb`)
    - Fix `cif2feffinp` docstring referring to a non-existent `cif_sites()` function: it now documents how to list valid `absorber_site` values via `cif_cluster(...).atom_sites` / `.atom_site_labels` or `get_structure(...).show_unique_sites()` (#19)
    - `CIF_Cluster.absorber_sites` now holds 1-based unique-site indexes, consistent with `atom_sites` and the `absorber_site` argument (was 0-based)
    - Absorber sites are now matched on the exact element symbol in `CIF_Cluster` and `XasStructure` (`absorber_sites`, `get_absorber_indexes()`, `absorber_idx`, `get_occupancy()`): previously a substring match, so e.g. absorber `C` also selected `Co` sites; new helper `larixite.struct.xas.site_has_element()`

### Tests

    - Added tests for analysis, visualization, and fdmnes input modules

## [2026.1.0 - 18-May-2026]

### web application

    - Separate FEFF and FDMNES sections for XAS input generation
    - FDMNES: added optimization checkbox
    - FDMNES: added Green formalism checkbox
    - Added more tests

### `fdmnes`

    - Update to FDMNES version March 2026
    - Add `make_sbatch` with a template for the ESRF SLURM scheduler
    - Add `optimize : bool = False` option in `FdmnesXasInput` class to control if the input parameters are optimized (= more accurate calcuation, but slower) or not
    - `write_input()` defaults to `$HOME/.larixite/fdmnes/{job_prefix}_{YYMMDD_HHMMSS}`

### `feff`

    - add more commented-out Feff cars with parameter hints
    - add atom count and default valus for `l` in the ipot section
    - fix exchange card to include `vr` and `vi`.
    - better handling of clusters larger than 8 Ang.

### `struc2xas`

    - Fully migrated from `larch.xrd.struc2xas` (and removed there)
    - Make `struc2xas` *deprecated* and start refactoring

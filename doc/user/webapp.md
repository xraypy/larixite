# Web application

The web application generates the input files for FEFF and FDMNES from a crystal structure, without writing any code.
The structure comes from the
[American Mineralogist Crystal Structure Database](https://rruff.geo.arizona.edu/AMS/amcsd.php) (AMCSD) or from your own
CIF file. The application prepares the input files only: you run the calculations with FEFF or FDMNES on your computer.

It is available at <https://millenia.cars.aps.anl.gov/larixite>, or you can
[run it on your computer](#run-it-on-your-computer).

## 1. Choose the structure

### From the database

Fill in one or more fields and click on **Search for CIFs**.

![Search for hematite in the database](../_static/webapp_search.png)

Mineral Name
: Part of the name is enough, in upper or lower case: `hem` finds hematite and hemimorphite, but also hashemite. Use at
  least three letters: a shorter name must be the full name of the mineral.

Include Elements
: The elements that must be in the structure, separated by commas, for example `Zn, S`.

Include only the elements listed
: If selected, which is the default, the structure contains the elements listed above and no others. With `Zn, S` you get
  sphalerite and wurtzite. Clear it to get also the structures with more elements.

Exclude Elements
: The elements that must not be in the structure. It is used only if *Include only the elements listed* is not selected,
  or if you do not list any element to include.

The structures found are listed on the left, 500 at most, with their formula, mineral name, journal and year. The same
mineral often appears several times, for example measured at different temperatures or pressures. Click on a structure
to select it, and read its CIF text at the bottom of the page to check that it is the right one.

### From your own file

On the start page, click on **Upload a CIF file** and choose a file with the extension `.cif`. Other formats, such as
XYZ, are not accepted: use larixite from Python for them.

To go back to the start page, click on the title at the top.

## 2. Set the calculation

After you select a structure, the form **Generate XAS Input File** appears.

![Input files for FDMNES, for hematite](../_static/webapp_fdmnes.png)

Absorbing Atom
: The absorbing element, among those of the structure.

Edge
: The absorption edge. The default is K: choose L3 for the heavy elements, if this is the edge you measured.

Cluster Size
: Radius in Å around the absorbing atom, from 2 to 40 (default 7). For FDMNES it is the radius of the calculation
  (`Radius`). The time of the calculation increases quickly with it.

Include H atoms
: Keep the hydrogen atoms in the cluster. It is used only for FEFF.

## 3. Generate the input files

### FEFF

Click on **Generate Feff Input**. There is one file for each inequivalent site of the absorbing element. For example,
magnetite (Fe{sub}`3`O{sub}`4`) gives two files, for the tetrahedral and the octahedral iron. To compare with an
experiment, calculate all the sites and average the spectra, weighted by the number of atoms of each site.

If some sites of the crystal are partially occupied, the atoms of the cluster are chosen randomly.

### FDMNES

Two options are available:

Use Green formalism on a muffin-tin potential
: Multiple scattering, faster but less accurate. This is the default. If you clear it, FDMNES uses the finite difference
  method, which is much slower.

Optimize input parameters
: Let larixite turn on some options: the self-consistent calculation (always), the quadrupole transitions if the absorber
  is a transition metal, and the relativistic calculation and the spin-orbit coupling if there are heavy atoms. The
  calculation is more accurate but slower.

Click on **Generate FDMNES Input**. There is a single input file, because FDMNES calculates all the sites of the absorbing
element, and `fdmfile.txt`, which gives FDMNES the name of the input file.

All the parameters of FDMNES are described in the
[list of the FDMNES input parameters](../developer/fdmnes_inputs.md).

## 4. Download and run

The files are listed on the right, under **Download Results**. The ZIP file contains all of them, with the CIF file. The
other links show a single file in the browser.

- **FEFF**: FEFF reads a file with the name `feff.inp`. Put each input file in its own directory and rename it.
- **FDMNES**: keep the input file and `fdmfile.txt` in the same directory, and run FDMNES there.

The input files are plain text. Check them before the calculation, and edit them if you need other options.

(run-it-on-your-computer)=
## Run it on your computer

With [pixi](https://pixi.sh), in the directory of the source code:

```bash
pixi run web
```

If you do not have pixi, install it with `curl -fsSL https://pixi.sh/install.sh | bash` (Linux, macOS) or
`winget install prefix-dev.pixi` (Windows), then open a new terminal.

With pip:

```bash
pip install ".[web]"
python run_local.py
```

Then open <http://127.0.0.1:11564/> in your browser. Press `Ctrl+C` in the terminal to stop the application.

- At the first start, the full database (27 MB) is downloaded to `~/.larch`. Without a connection, a smaller version is
  used, which is included in larixite.
- The CIF files that you upload are saved in your home directory. A file with the same name is overwritten.
- `run_local.py` is for your own use. It runs in debug mode: do not make it accessible from the network.

## Problems

If a CIF file cannot be read, or an input file looks wrong, open an
[issue](https://github.com/xraypy/larixite/issues) and attach the CIF file.

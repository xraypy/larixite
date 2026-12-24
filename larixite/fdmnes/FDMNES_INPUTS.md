# FDMNES input parameters

- **FDMNES version**: Revision 15th of July 2025 (`main.f90:53`)
- **Date of this list**: 2026-12-24
- **Source references**: `file:line` in the Fortran source of this version, `fdmnes_fortran_prog_2025_07_15`
- **Page**: page of the User's Guide distributed with this version (`Manual_Eng.pdf`), `-` if the keyword is not described there

This list contains the 360 keywords declared in `main.f90:335-390`. The reference is the FDMNES source code: other
versions of FDMNES can have other keywords, defaults and line numbers.

## How the input file is read

- One keyword per line, its values on the following lines. Upper and lower case are equivalent.
- **Only the first 9 characters are read** (`identmot`, `main.f90:1833`): `Polarize` and `Polarized` are the same
  keyword, and so are all the words starting with `Atom_B_iso`. This list gives the full names of the manual.
- Many keywords have [other accepted names](#other-accepted-names).
- `!` starts a comment.
- The lines between `Jump` and `Endjump` are skipped. `End` stops the reading.
- The input is divided between the parts of the program (calculation, convolution, fit...), each one with its list of
  keywords. A keyword which is not in any list goes to the part of the keyword before it. If that part does not know
  it, the program stops with "Line not understood in the indata file".

In the tables, `[...]` is an optional value and `-` means no value. The default "off" or "on" is for the keywords
without values, which switch an option. When there are two source references, the first one is where the value is stored
and the second one where the dimensions of the arrays are calculated.

## General, files and output

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Filout` | file name, without extension | `fdmnes_out` | Prefix of all the output files, it can contain a directory. A `.txt` extension is removed | `main.f90:796` | 17 |
| `Comment` | one line of text | - | Comment copied in the output files | `main.f90:771` | 49 |
| `Header` | - | off | Write a header in the output files: FDMNES version, date, edge energy and convolution parameters. Needed by Larix (XAS Viewer) | `main.f90:763` | 59 |
| `Python` | - | off | Replace the parentheses in the column names with underscores | `lecture.f90:2929` | 59 |
| `Length_line` | integer | 10001 | Maximum number of columns when reading a file | `main.f90:766` | 58 |
| `File_in` | file name | - | Data file for the independent Gaussian convolution, see `Conv_gaus`. `.txt` or `.dat` is added if the file is not found | `main.f90:775` | 70 |
| `Conv_gaus` | real | - | Independent tool: convolve the columns of `File_in` with a Gaussian of this standard deviation (not FWHM as in `Gaussian`), in the units of the first column. The result is written in `Filout` | `convolution.f90:5626` | 70 |
| `Extract` | file name (`..._bav.txt`) | - | Take the electronic structure of the absorbing atoms from a previous calculation, to compute for example other polarizations | `lecture.f90:2752`, `lecture.f90:202` | 25 |
| `Readfast` | - | off | Fast reading of a long list of atoms | `lecture.f90:4539`, `lecture.f90:631` | - |
| `Memory_save` | - | off | Save memory with an approximation on the potential, for materials with low symmetry | `lecture.f90:4539`, `lecture.f90:1061` | 58 |
| `Energpho` | - | off | Output energies as photon energies instead of energies relative to the Fermi level | `lecture.f90:2816` | 22 |
| `Allsite` | - | off | Write also the signal of each atom, in `_atom1.txt`, `_atom2.txt`... | `lecture.f90:3238` | 47 |
| `Xan_atom` | - | off | Add the absorption of the isolated atom in the last column | `lecture.f90:2740`, `lecture.f90:338` | 49 |
| `Powder` | - | off | Powder average, in the RIXS calculations | `lecture.f90:2870` | - |

## Verbosity and tests

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Check` | up to 30 integers, 0 to 4 | 1 for all | Detail of the output in the `_bav.txt` file, one level for each routine, see [Check levels](#check-levels) | `main.f90:681` | 52 |
| `Check_all` | [level] | 3 | Same level for all the routines | `main.f90:733` | 52 |
| `No_check` | - | - | Level 0 for all the routines | `main.f90:742` | 52 |
| `Check_pot` | [level] | 3 | Level for the potential (indexes 10 to 13 and 16) | `main.f90:695` | 52 |
| `Check_sph` | [level] | 3 | Level for the routine `sphere` (index 18) | `main.f90:695` | 52 |
| `Check_mat` | [level] | 3 | Level for the multiple scattering or finite difference matrices (index 19) | `main.f90:695` | 52 |
| `Check_tens` | [level] | 3 | Level for the tensors (index 20) | `main.f90:695` | 52 |
| `Check_coabs` | [level] | 3 | Level for the routine `coabs`, the output of the spectra (index 21) | `main.f90:695` | 52 |
| `Check_tddft` | [level] | 3 | Level for the TDDFT routines (indexes 22 to 25) | `main.f90:695` | - |
| `Check_rixs` | [level] | 3 | Sets the level of index 29 | `main.f90:695` | - |
| `Check_conv` | [level] | 3 | Level for the convolution (index 30): writes the curve of the broadening also when the convolution is run alone | `main.f90:695` | 52 |
| `Check_mpi` | - | off | In parallel runs, write a `_bav` file also for each of the other processes | `main.f90:721` | 52 |
| `Test_case` | list of integers | none | Switch on the code variants with these numbers, for the developers | `main.f90:664` | - |

## Crystal and molecule structure

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Crystal` | cell, then one line per atom | - | Periodic structure. Cell: `a b c [alpha beta gamma]` in Å and degrees (angles 90 if omitted). Atoms: `Z x y z`, in fractions of the cell; extra columns are declared by `Occupancy` and `Atom_B_iso`. With `Atom`, the first column is the index of the atom type instead of Z; a negative index reverses the spin | `lecture.f90:4028`, `lecture.f90:747` | 17 |
| `Crystal_t` | as `Crystal` | - | As `Crystal`, with the occupancy column | `lecture.f90:4028`, `lecture.f90:747` | - |
| `Molecule` | as `Crystal` | - | Non periodic structure, same format as `Crystal`. With two numbers in the cell line (`a c`) the coordinates are cylindrical, with one (`a`) they are spherical | `lecture.f90:4028`, `lecture.f90:747` | 18 |
| `Molecule_t` | as `Molecule` | - | As `Molecule`, with the occupancy column. Any longer word starting with `Molecule_` is read in the same way | `lecture.f90:4028`, `lecture.f90:747` | - |
| `Cif_file` | file name | - | Structure from a CIF file. `.cif` is added if there is no extension | `lecture.f90:4242`, `lecture.f90:834` | 19 |
| `Crystal_c` | file name | - | Same as `Cif_file`: the name is replaced before it is compared with the list | `main.f90:1926` | - |
| `Pdb_file` | file name | - | Structure from a PDB file, with its occupancies. `.pdb` is added if there is no extension | `lecture.f90:4142`, `lecture.f90:974` | 19 |
| `Spgroup` | symbol, maximum 13 characters | - | Space group (`Fd-3m:1` or `227:1`), then only the non equivalent atoms are listed. The positions need about 10 digits | `lecture.f90:4021`, `lecture.f90:322` | 18 |
| `Occupancy` | - | off | Declares a column with the occupancy (0 to 1) after the atom positions | `lecture.f90:4539`, `lecture.f90:334` | 19 |
| `Atom_B_iso` | - | off | Declares a column with the isotropic Debye parameter B = 8π²⟨u²⟩, in Å². The order of the columns is the order of the keywords in the file | `lecture.f90:2392`, `lecture.f90:331` | 32 |
| `Atom_U_iso` | - | off | As `Atom_B_iso`, with ⟨u²⟩ in Å² | `lecture.f90:2398`, `lecture.f90:331` | 32 |
| `Atom_B_ani` | - | off | As `Atom_B_iso`, anisotropic: 1 to 3 columns (xx, yy, zz). Put it after `Occupancy` | `lecture.f90:2395`, `lecture.f90:328` | 32 |
| `Atom_U_ani` | - | off | As `Atom_B_ani`, with ⟨u²⟩ in Å² | `lecture.f90:2401`, `lecture.f90:328` | 32 |
| `ATA` | - | off | Accept atoms sharing the same position when the cluster is built, instead of keeping only one of them | `lecture.f90:2389` | - |
| `Dpos` | 3 reals, Å | 0 0 0 | Displacement of the absorbing atom from its position in the structure | `lecture.f90:4446` | 46 |
| `Doping` | `Z index` | - | Replace the atom with this index with a diluted dopant of atomic number Z, which is the absorber. The cluster and its symmetry are kept | `lecture.f90:2610`, `lecture.f90:196` | 24 |
| `Test_dist_min` | real, Å | 0.7 a₀ (0.37 Å) | Minimum distance accepted between two atoms | `lecture.f90:4450` | - |
| `Symsite` | list of groups of atoms | automatic | Impose the equivalent atoms: number of groups, then for each one the number of atoms and the lines `symmetry-code [x y z]`. The codes are in the manual | `lecture.f90:3301` | 53 |
| `PointGroup` | symbol | automatic | Impose the point group of the cluster (Schoenflies or international symbol) | `lecture.f90:3998` | 52 |
| `Symmol` | - | off | Take the absorber as not excited when looking for the symmetry of the cluster. Automatic when there is no core hole | `lecture.f90:4018` | - |

## Absorber and edge

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Absorber` | list of indexes | 1 | Index of the absorbing atoms in the structure; one output file for each index | `lecture.f90:3818`, `lecture.f90:211` | 21 |
| `Z_absorber` | list of Z | Z of the first atom | All the atoms with these atomic numbers absorb | `lecture.f90:4515`, `lecture.f90:228` | 21 |
| `Edge` | `K`, `L1`, `L23`, `M45`... | `K` | Absorption edge. The edges with the same (n, l) can be calculated together: `L23`, `M23`, `M45`, `N23`, `N45` | `lecture.f90:3059` | 22 |
| `Nonexc` | - | by edge | No core hole and no screening in the absorber. It is the default at all the edges except K, L1, M1... | `lecture.f90:3778` | 55 |
| `Excited` | - | by edge | Put the core hole in the absorber at the edges where it is not the default (L23, M45...) | `lecture.f90:3782` | 55 |
| `Screening` | `[n l] charge [charge_dn]` | 1 electron | Screening charge of the core hole, on the first non full valence orbital or on the orbital (n, l). With two charges: spin up and spin down | `lecture.f90:3012`, `lecture.f90:1064` | 39 |
| `Core_resolved` | - | only if magnetic | Output resolved by initial core state | `lecture.f90:2911` | 58 |
| `No_core_resolved` | - | off | Output not resolved by initial core state, also in magnetic calculations | `lecture.f90:2914` | - |
| `Core_energy_tot` | - | off | Use the total energy of the core states instead of the Kohn-Sham energy, for the shift between absorbing atoms | `lecture.f90:2527` | 50 |
| `Epsii` | real, eV | calculated | Reference energy of the initial state, it shifts the spectra | `main.f90:756` | 46 |
| `Delta_Epsii` | real, eV | calculated | Impose the energy difference between the two edges calculated together | `lecture.f90:4457` | - |
| `Delta_edge` | real, eV | 0 | Shift of the first edge when two edges are calculated together | `main.f90:842` | - |
| `Shift_core` | reals, eV, on one or more lines | 0 | Shift of each core state | `main.f90:855` | - |

## Energy range and cluster

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Range` | `E0 step1 E1 step2 E2`... in eV | `-5 0.5 60` | Energy grid relative to the Fermi level, with an odd number of values | `lecture.f90:2774`, `lecture.f90:374` | 22 |
| `Rangel` | `Emin step Emax` in eV | - | Energy grid with an increasing step: the value is the step at the Fermi level | `lecture.f90:2774`, `lecture.f90:374` | 22 |
| `Radius` | `R` or `R1 E1 R2 E2 R3`... | 3.0 Å | Cluster radius in Å. With more values: R1 up to the energy E1 (eV), R2 up to E2... | `lecture.f90:2982`, `lecture.f90:341` | 17 |
| `Rpotmax` | real, Å | radius + 2.5 Å | Radius of the cluster used for the superposition of the atomic potentials and for the point group | `lecture.f90:3001` | 43 |
| `Multrmax` | integer | 1 | Multiplies the 2.5 Å layer added to the radius, see `Rpotmax` | `lecture.f90:2996` | - |
| `Noncentre` | - | off | Keep the origin of the structure as centre of the cluster, instead of the absorber | `lecture.f90:3162` | 43 |
| `Center` | `[x y z]` | on the absorber | Centre of the cluster, in fractions of the cell. Without values it is the centre of the atoms | `lecture.f90:3166` | 44 |
| `Center_abs` | `[x y z]` | on the absorber | As `Center`, but the automatic centre is computed with the absorbing species only | `lecture.f90:3192` | 44 |
| `Center_s` | `x y` | - | Centre on an axis parallel to c, for the surfaces | `lecture.f90:3181` | 44 |
| `No_cluster_rot` | - | off | Do not rotate the cluster to follow its symmetry axes: the density of states stays in the basis of the crystal. It can be slower | `lecture.f90:3762` | 59 |
| `One_run` | - | off | All the absorbing atoms of the same species in a single calculation, neglecting the effect of the excitation. They must all be inside the radius | `lecture.f90:4461` | 49 |
| `One_run_s` | `[thickness]`, Å | 0.3 | As `One_run`, for the non equivalent atoms in each layer of a surface | `lecture.f90:4465` | 49 |
| `Cyl_pot` | - | off | Surfaces: cylindrical cluster, from the absorber to the surface, for the superposition of the potentials | `lecture.f90:2597` | 50 |
| `Cyl_SCF` | - | off | As `Cyl_pot`, also for the self-consistent calculation | `lecture.f90:2600` | 51 |

## Calculation method

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Green` | - | off (finite differences) | Multiple scattering (Green functions) with a muffin-tin potential, instead of the finite difference method | `lecture.f90:3537` | 22 |
| `Muffintin` | - | off | Muffin-tin potential with the finite difference method | `lecture.f90:3638` | 55 |
| `Adimp` | `d` or `d1 E1 d2 E2 d3`... | 0.25 Å | Finite differences: distance between the grid points. With more values it changes with the energy, as `Radius` | `lecture.f90:3646`, `lecture.f90:357` | 55 |
| `Iord` | integer | 4 | Finite differences: order of the expansion of the Laplacian | `lecture.f90:3641` | 55 |
| `Overad` | real, Å | 0 | Finite differences: extends the calculation sphere beyond the last atom | `lecture.f90:3006` | 46 |
| `FDM_comp` | - | off | Finite differences with complex energy | `lecture.f90:2690` | - |
| `Eimag` | `width` or lines `E width`, eV | 0 | Imaginary part of the energy, to broaden narrow states. The manual gives it for the `Green` mode | `lecture.f90:3986`, `lecture.f90:465` | 42 |
| `Lmax` | integer | -1 | Maximum l in the atoms. Positive: fixed value; negative: formula kR = √(l(l-1)) plus the absolute value | `lecture.f90:3661` | 56 |
| `Lmaxfree` | - | off | No upper limit on the maximum l in the atoms, which otherwise depends on Z | `lecture.f90:3666` | 56 |
| `Lmaxso` | integer | -5 | As `Lmax`, for the outer sphere (finite differences) | `lecture.f90:3674` | 56 |
| `Lmax_DOSout` | integer | by Z | Maximum l in the output of the density of states and COOP (1 for Z ≤ 18, 2 for Z ≤ 54, then 3) | `lecture.f90:3669` | 49 |
| `Spinorbit` | - | off | Spin-orbit coupling for the valence and conduction states, it includes the relativistic calculation. 4 to 8 times slower | `lecture.f90:2908`, `lecture.f90:484` | 33 |
| `Relativism` | - | off | Scalar relativistic calculation, recommended when there are atoms with Z > 36 | `lecture.f90:2932` | 33 |
| `Nonrelat` | - | off | Non relativistic calculation | `lecture.f90:2935` | 33 |
| `Z_nospinorbite` | Z | - | No spin-orbit coupling on the atoms with this atomic number | `lecture.f90:2955` | - |
| `Magnetism` | - | off | Spin polarized calculation without spin-orbit. The configuration for the two spins is given with `Atom` or `Atom_conf` | `lecture.f90:4539`, `lecture.f90:539` | 33 |
| `Axe_spin` | 3 reals | `0 0 1` | Spin axis, in the basis of the cell | `lecture.f90:2924` | 35 |
| `Ang_spin` | 3 reals, degrees | `0 0 0` | Spin axis as Euler angles: around z, new y, new z | `lecture.f90:2917` | 35 |
| `Spin_axis_free` | - | off | Sets the internal flag `Spin_axis_free`, on the local spin axis of the atoms | `lecture.f90:2404` | - |
| `Rydberg` | `[radius]` | off | Add an outer region with a -1/r potential, to analyse the Rydberg series | `lecture.f90:2891` | 43 |
| `Eneg` | - | off | Finite differences: accept a negative kinetic energy, no minimum value. Not used with `TDDFT` or `Optic` | `lecture.f90:2883` | - |
| `Not_eneg` | - | off | `Green` or `FDM_comp`: apply the minimum kinetic energy, as with the finite differences | `lecture.f90:2888` | - |
| `E_out_min` | `[E_atom] E_out`, eV | `0.2 1` | Minimum kinetic energy, in the atoms and in the outer sphere, for the bound states. One value is used for both | `lecture.f90:2873` | 54 |
| `Base_reel` | - | on | Connection to the continuum with real functions (Neumann, Bessel) | `lecture.f90:2902` | - |
| `Base_comp` | - | off | Connection to the continuum with complex functions (Bessel, Hankel) | `lecture.f90:2905` | 53 |
| `Ylm_comp` | - | off | Force the use of complex spherical harmonics | `lecture.f90:4454` | - |
| `Normaltau` | - | off | Multiple scattering: invert the matrix (1 + τG) | `lecture.f90:3159` | 55 |
| `Solsing` | - | off | Keep only the singular solution, for tests | `lecture.f90:3548` | - |
| `No_solsing` | - | off | Neglect the singular solution, for tests | `lecture.f90:3552` | - |
| `No_renorm` | - | off | Finite differences: do not normalize the atomic radial functions | `lecture.f90:2941` | - |
| `BSC_SCF` | - | off | Band structure calculation: read, but the call is commented out in this version | `lecture.f90:2407` | - |

## Atoms and potential

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Atom` | for each type `Z n_orb (n l pop)`... | neutral atoms | Atom types with their valence configuration. The structure then contains the index of the type. In spin polarized calculations `pop` is given for spin up and spin down | `lecture.f90:3872`, `lecture.f90:690` | 20 |
| `Atom_conf` | `n_at index`... `n_orb (n l pop)`... | neutral atoms | Valence configuration of the atoms with these indexes only, the structure keeps the atomic numbers. The index 0 is the dopant of `Doping` | `lecture.f90:3829`, `lecture.f90:640` | 20 |
| `Atom_nsph` | `n_at index`... `n_orb`, then one line per orbital | - | Non spherical orbitals (finite differences), as coefficients in (l, m) followed by the population. Used together with `Atom_conf` | `lecture.f90:3936`, `lecture.f90:670` | 41 |
| `Dilatorb` | lines `type orbital coefficient` | - | Expand or contract the valence orbitals. The type 0 is the excited absorber | `lecture.f90:3967`, `lecture.f90:542` | 42 |
| `Chfree` | - | off | Do not check that the cell or the molecule is neutral | `lecture.f90:3684` | 41 |
| `Clementi` | - | off | Clementi and Roetti atomic basis (Z < 55), without SCF | `lecture.f90:2734` | 40 |
| `Nrato` | integer | 600 | Number of radial points of the atomic calculation | `lecture.f90:2991` | 48 |
| `Ray_max_dirac` | real, Å | 10.58 (20 a₀) | Maximum radius of the atomic orbitals | `lecture.f90:3558` | 59 |
| `Hedin` | - | on, except with `Flapw` or `Optic` | Hedin-Lundqvist and Von Barth exchange-correlation potential | `lecture.f90:3687` | 47 |
| `Perdew` | - | off | Perdew-Wang exchange-correlation potential. Default with `Optic` | `lecture.f90:3690` | 39 |
| `PBE96` | - | off | Perdew-Burke-Ernzerhof (GGA) exchange-correlation potential | `lecture.f90:3693` | 39 |
| `Xalpha` | real | - | Xα potential with this parameter. With `Flapw`: keep the imported potential independent of the energy | `lecture.f90:3696` | 39 |
| `Full_potential` | `[lmax]` | off (1 if no value) | Non spherical potential inside the atomic spheres, expanded up to this l | `lecture.f90:2693` | - |
| `V0imp` | 1 or 2 reals, eV | calculated | Interstitial potential at the Fermi energy, the second value is for spin down | `lecture.f90:3974` | 42 |
| `Vmax` | real, eV | no limit | Maximum value of the potential, for example -6 for a molecule in solution (finite differences) | `lecture.f90:3981` | 42 |
| `Norman` | - | off | Muffin-tin radii with the Norman procedure | `lecture.f90:3555` | 57 |
| `Overlap` | real | 0.1 | Overlap between the muffin-tin spheres (0.1 is 10%) | `lecture.f90:3633` | 57 |
| `Rmtg` | reals, Å | calculated | Muffin-tin radius for each atom type. It sets the overlap to 0 | `lecture.f90:3597` | - |
| `Rmtg_Z` | lines `Z radius`, Å | calculated | Muffin-tin radius for each atomic number | `lecture.f90:3614` | 57 |
| `Rmtv0` | 1 or 2 reals, eV | - | Muffin-tin radius where the atomic potential is equal to this interstitial potential | `lecture.f90:3625` | 57 |
| `Rmt` | reals, Å | about 0.65 | Finite differences: radius of the spherical region for each atom type | `lecture.f90:3656` | 55 |
| `Supermuf` | - | off | Continuous potential at the muffin-tin radius | `lecture.f90:2835` | 57 |
| `D_max_pot` | real, Å | 2.5 | Maximum distance used in the evaluation of the potential on the grid | `lecture.f90:4529` | - |
| `Rcharge` | reals, Å, one per line | muffin-tin radius | Radius for the integration of the atomic charge given in the output, for each atom type | `lecture.f90:3573` | 58 |
| `Rcharge_Z` | lines `Z radius`, Å | muffin-tin radius | As `Rcharge`, for each atomic number | `lecture.f90:3587` | 58 |
| `Rionic` | lines `Z radius`, Å | tabulated | Ionic radius, used only for the charge given in the `_bav.txt` file | `lecture.f90:3563` | 58 |

## Self-consistency and Hubbard correction

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `SCF` | `[N_self [P_self [Delta_E_conv]]]` | off | Self-consistent calculation of the potential | `lecture.f90:3731` | 35 |
| `N_self` | integer | 100 | Maximum number of SCF cycles | `lecture.f90:3758` | 36 |
| `P_self` | real | 0.1 | Initial weight of the new cycle in the mixing of the densities | `lecture.f90:3750` | 36 |
| `P_self_max` | real | 1 | Maximum value of this weight. If the SCF is unstable, set it equal to `P_self` | `lecture.f90:3754` | 36 |
| `Delta_E_conv` | real, eV per atom | 0.1 | Convergence criterion on the total energy | `lecture.f90:3727` | 36 |
| `R_self` | real, Å | radius | Cluster radius for the SCF. Without `SCF`, for the evaluation of the Fermi energy: minimum between the radius and 3.5 Å | `lecture.f90:3765` | 36 |
| `SCF_step` | real, eV | 0.1 | Energy step of the SCF | `lecture.f90:4533` | - |
| `SCF_exc` | - | off | SCF with the excited absorber. It switches on `SCF` | `lecture.f90:3770` | 36 |
| `SCF_non_exc` | - | on | SCF with the non excited absorber. It switches on `SCF` | `lecture.f90:3774` | - |
| `SCF_abs` | - | automatic | Take the cutting energy from the number of electrons in the absorbing atom | `lecture.f90:3747` | - |
| `SCF_mag_free` | - | off | Let the spin polarization change during the SCF | `lecture.f90:2737` | 36 |
| `SCF_smooth` | - | off | Smoothing procedure for the cases where the SCF is difficult to converge | `lecture.f90:3288` | 37 |
| `One_SCF` | - | off | A single SCF for all the absorbing atoms | `lecture.f90:4471` | - |
| `No_Fermi` | - | off | Do not calculate the Fermi energy (without `SCF`) | `lecture.f90:3785` | 35 |
| `Full_atom` | - | off | In the SCF, take as equivalent only the atoms related by the point group of the cluster, not by the space group. Useful for the oxides | `lecture.f90:3815` | 50 |
| `Hubbard` | reals, eV | 0 | Hubbard parameter (U-J) for each atom type | `lecture.f90:3788`, `lecture.f90:248` | 37 |
| `Hubbard_Z` | lines `Z U`, eV | 0 | Hubbard parameter (U-J) for each atomic number | `lecture.f90:3805`, `lecture.f90:248` | 37 |

## Transitions and polarization

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `E1E1` | - | on | Electric dipole transitions | `lecture.f90:3084` | - |
| `Quadrupole` | - | off | Electric quadrupole transitions: E1E2 and E2E2 | `lecture.f90:3078`, `lecture.f90:475` | 23 |
| `Octupole` | - | off | Electric octupole transitions: E1E3 and E3E3 | `lecture.f90:3081` | 23 |
| `Dipmag` | - | off | Magnetic dipole transitions: E1M1 and M1M1 | `lecture.f90:3120` | 23 |
| `Quadmag` | - | off | Magnetic quadrupole transitions: E1M2, E2M2, M1M2 and M2M2 | `lecture.f90:3125` | - |
| `Dip_rel` | - | off | Relativistic (spin-position) term in the dipole transitions | `lecture.f90:2685` | 23 |
| `E1E2` | - | off | Dipole-quadrupole component only | `lecture.f90:3087`, `lecture.f90:478` | 23 |
| `E1E3` | - | off | Dipole-octupole component only | `lecture.f90:3090` | 23 |
| `E1M1` | - | off | Electric dipole-magnetic dipole component only | `lecture.f90:3093` | 23 |
| `E1M2` | - | off | Electric dipole-magnetic quadrupole component only | `lecture.f90:3096` | - |
| `E2E2` | - | off | Quadrupole-quadrupole component only | `lecture.f90:3102`, `lecture.f90:481` | 23 |
| `E2M2` | - | off | Electric quadrupole-magnetic quadrupole component only | `lecture.f90:3105` | - |
| `E3E3` | - | off | Octupole-octupole component only | `lecture.f90:3108` | 23 |
| `M1M1` | - | off | Magnetic dipole-magnetic dipole component only | `lecture.f90:3111` | 23 |
| `M1M2` | - | - | Magnetic dipole-magnetic quadrupole component. Use `Quadmag` | `main.f90:365` | - |
| `M2M2` | - | off | Magnetic quadrupole-magnetic quadrupole component only | `lecture.f90:3114` | - |
| `No_E1E1` | - | off | Switch off E1E1 | `lecture.f90:3132` | 23 |
| `No_E1E2` | - | off | Switch off E1E2 | `lecture.f90:3141` | 23 |
| `No_E1E3` | - | off | Switch off E1E3 | `lecture.f90:3138` | 23 |
| `No_E2E2` | - | off | Switch off E2E2 | `lecture.f90:3135` | 23 |
| `No_E3E3` | - | off | Switch off E3E3 | `lecture.f90:3144` | - |
| `Lplus1` | - | off | Only the transitions l → l+1 | `lecture.f90:2899` | 43 |
| `Lminus1` | - | off | Only the transitions l → l-1 | `lecture.f90:2896` | 43 |
| `Ldipimp` | 3 integers | all | Impose the components of the dipole tensor, for tests | `lecture.f90:3147` | - |
| `Lquaimp` | 3 lines of 3 integers | all | Impose the components of the quadrupole tensor, for tests | `lecture.f90:3152` | - |
| `Polarize` | lines `ex ey ez [kx ky kz] [weight]` | average only | Spectra for each polarization. Without lines: the polarizations chosen by the program. With lines: polarization, wave vector (needed by the quadrupole transitions) and weight in the average, in the normalized basis of the cell. A zero polarization vector with a wave vector is circular polarization | `lecture.f90:3208`, `lecture.f90:550` | 23 |
| `Mat_polar` | lines `ex ey ez kx ky kz` | - | Absorption matrix for the transmission through a sample, used with `Sample_thickness` and `Stokes` in the convolution | `lecture.f90:3233`, `lecture.f90:562` | 24 |

## Density of states, tensors and other output

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Density` | - | off | Projected density of states of the absorber, in `_sd0.txt` or `_sd1.txt` | `lecture.f90:2819` | 44 |
| `Density_all` | - | off | Projected density of states of all the atoms | `lecture.f90:2830` | 45 |
| `Density_comp` | - | off | Density of states with complex spherical harmonics | `lecture.f90:2822` | 45 |
| `Density_sp` | - | off | As `Density`, sets also the internal flag `Density_sp`, a different projection on the spherical harmonics | `lecture.f90:2826` | - |
| `Harm_tess` | - | off | Real (tesseral) harmonics instead of the cubic ones in the density of states | `lecture.f90:2642` | 45 |
| `COOP` | `[indexes]` | off | Crystal orbital overlap population, between these atoms and their neighbours. Without values: around the absorber | `lecture.f90:2506`, `lecture.f90:193` | 40 |
| `COOP_dist` | `[d_min] d_max`, Å | sum of the atomic radii | Distances between the atoms of the COOP | `lecture.f90:2511` | 40 |
| `COOP_z_axis` | - | off | z axis of the cluster for the COOP, instead of the direction of the bond | `lecture.f90:2524` | 40 |
| `Spherical` | - | off | Write the spherical tensors, in number of electrons | `lecture.f90:2742` | 45 |
| `Sphere_all` | - | off | As `Spherical`, with the contribution of the tensors to each polarization and reflection | `lecture.f90:2745` | 46 |
| `Cartesian` | - | off | Write the Cartesian tensors, in `_car.txt` | `lecture.f90:2749` | 46 |
| `Trace` | `n [a b c p q r]` | off | Write the potential along a line (n = 1), on a plane (2) or on all the points (3), in `_trace.txt`; 4: density and potential in "cube" format. Not with `Green` | `lecture.f90:2762` | 44 |

## Potential from Wien2k (FLAPW)

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Flapw` | 5 files (7 if spin polarized) | - | Structure and potential from Wien2k, one file per line: `.struct`, `.vcoul`, `.r2v`, `.clmsum` [, `.clmup`, `.clmdn`], core wave function. `Magnetism` or `Spinorbit` must be before it | `lecture.f90:3701`, `lecture.f90:1038` | 47 |
| `Flapw_psi` | as `Flapw`, without the last file | - | The core wave function is calculated by FDMNES | `lecture.f90:3701`, `lecture.f90:1038` | 47 |
| `Flapw_n` | 5 files (8 if spin polarized) | - | New Wien2k format, with an exchange-correlation file for each spin | `lecture.f90:3701`, `lecture.f90:1038` | 48 |
| `Flapw_n_p` | as `Flapw_n`, without the last file | - | As `Flapw_n`, the core wave function is calculated by FDMNES | `lecture.f90:3701`, `lecture.f90:1038` | 48 |
| `Flapw_s` | name of the file to write, then as `Flapw` | - | As `Flapw`, and save the potential | `lecture.f90:3701`, `lecture.f90:1038` | - |
| `Flapw_s_p` | as `Flapw_s`, without the last file | - | As `Flapw_s`, the core wave function is calculated by FDMNES | `lecture.f90:3701`, `lecture.f90:1038` | - |
| `Flapw_r` | name of the saved file, then the `.struct` file | - | Use the potential saved with `Flapw_s` | `lecture.f90:3701`, `lecture.f90:1038` | - |

## TDDFT and optics

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `TDDFT` | - | off | TDDFT calculation after the first one, for example for the L23 edges of the 3d metals | `lecture.f90:3029` | 37 |
| `RPA` | - | off | TDDFT with the Coulomb kernel only. It switches on `TDDFT` | `lecture.f90:3032` | 37 |
| `Kern_fac` | real | 2 (1 with `Optic`) | Factor on the kernel | `lecture.f90:3044` | - |
| `Kern_fast` | - | off | Kernel calculated once, with the wave functions at the Fermi energy | `lecture.f90:3050` | - |
| `Gamma_tddft` | - | automatic | Broadening in the calculation of χ₀ | `lecture.f90:3053` | - |
| `Lmax_tddft` | integer | by Z | Maximum l in the TDDFT part (with `Optic`, 2 for Z < 21, then 3) | `lecture.f90:3258` | 37 |
| `Dyn_g` | - | off | Exchange-correlation kernel diagonal in the initial states. It switches on `TDDFT` | `lecture.f90:3040` | - |
| `Dyn_eg` | - | off | Exchange-correlation kernel diagonal in the edges. It switches on `TDDFT` | `lecture.f90:3036` | - |
| `Atomic_scr` | - | off | Keep in the kernel only the terms with the l+1 states, for tests | `lecture.f90:3056` | - |
| `No_DFT` | - | off | Do not write the spectra before the TDDFT | `lecture.f90:2938` | - |
| `Optic` | - | off | Optical spectra, without core level | `lecture.f90:2731` | - |
| `Ephot_min` | real, eV | - | Minimum photon energy, with `Optic` | `lecture.f90:2978` | - |

## Non resonant inelastic scattering (NRIXS, X-ray Raman)

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `NRIXS` | list of q, Å⁻¹ | - | X-ray Raman spectra for these values of q, in `_nrixs` files | `lecture.f90:3261`, `lecture.f90:300` | 27 |
| `NRIXS_mono` | lines `q [qx qy qz]` | - | As `NRIXS`, for a single crystal, with the direction of q in the basis of the cell | `lecture.f90:3270`, `lecture.f90:300` | 27 |
| `Lmax_nrixs` | integer | 2 | Maximum l in the expansion of exp(iq·r) | `lecture.f90:3255`, `lecture.f90:251` | 27 |
| `All_nrixs` | - | off | Write the contribution of each l | `lecture.f90:3241` | 27 |

## Resonant inelastic scattering (RIXS)

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `RIXS` | `[emission level]`, then lines `qx qy qz [angle]` | off | RIXS calculation. With an emission level (`L3`, `M45`...) it is core to core (HERFD). It switches off `Green` | `lecture.f90:4497`, `lecture.f90:254` | - |
| `Full_xanes` | as `RIXS` | off | In this version it is read exactly as `RIXS` | `lecture.f90:254` | - |
| `RIXS_energy` | as `Range` | - | Grid of the incident energies | `lecture.f90:2782`, `lecture.f90:374` | - |
| `RIXS_only` | - | off | Do not write the XANES spectra | `main.f90:852` | - |
| `Theta_in` | `angle` or `min step max`, degrees | - | Incidence angle | `lecture.f90:2848`, `lecture.f90:518` | - |
| `Two_theta` | `angle` or `min step max`, degrees | - | Scattering angle | `lecture.f90:2838`, `lecture.f90:488` | - |
| `Theta_2theta` | lines `theta [2theta]`, degrees | - | Pairs of incidence and scattering angles; 2theta is twice theta if omitted | `lecture.f90:2858`, `lecture.f90:509` | - |
| `Delta_gauss_rixs` | real, eV | 0 | Width of the Gaussian broadening on the energy loss | `lecture.f90:2603` | - |
| `Eloss_max` | real, eV | 10000 | Maximum energy loss | `lecture.f90:2680` | - |
| `Epsif` | real, eV | calculated | Reference energy of the final state | `lecture.f90:2614` | - |
| `Moment_conservation` | - | off | Conservation of the momentum | `lecture.f90:4494` | - |
| `All_trans` | `[1 to 4]` | 1 (4 if no value) | Number of transitions in the indirect process. Always 1 when an emission level is given before it | `lecture.f90:3244` | - |
| `Only_indirect` | - | off | Only the indirect process | `lecture.f90:2759` | - |

## Resonant diffraction

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `DAFS` | one line per reflection | - | Resonant diffraction spectra. `h k l`, then the polarizations (1 σ, 2 π, 3 right, 4 left, 5 linear with an angle, 10 scan) in and out and the azimuth; without the azimuth: scan. With only `h k l`, the next two lines contain the polarization and wave vectors | `lecture.f90:3326`, `lecture.f90:571` | 28 |
| `DAFS_2D` | one line per reflection | - | Reflections given with the operation mode of the diffractometer: `h k l` or `h k l_min l_step l_max`, 5 integers for the mode, then the fixed angles | `lecture.f90:3448`, `lecture.f90:571` | 89 |
| `DAFS_exp` | 3 lines of matrix, then `angle` and file name | - | Reflections taken from the experimental files, with the orientation matrix | `lecture.f90:3509`, `lecture.f90:608` | 30 |
| `Zero_azim` | 3 reals | c axis | Vector defining the origin of the azimuth, in the basis of the cell | `lecture.f90:3543` | 29 |
| `Step_azim` | real, degrees | 2 | Step of the azimuthal scans | `lecture.f90:3291` | 31 |
| `Setaz` | 3 integers `h k l` | `0 0 1` | Reference reciprocal vector for the angle psi, with `DAFS_2D` | `lecture.f90:4512` | 91 |
| `Mat_UB` | 9 reals | - | Experimental UB matrix | `lecture.f90:4477` | 91 |
| `Self_abs` | - | off | Self-absorption correction of the diffracted intensities | `lecture.f90:4539`, `lecture.f90:634` | 30 |
| `Full_self_abs` | - | off | Self-absorption with birefringence. The reflections must be given with the polarizations σσ, σπ, πσ, ππ, in this order | `lecture.f90:4539`, `lecture.f90:637` | 31 |
| `No_res_mag` | real | 1 | Factor on the non resonant magnetic scattering | `lecture.f90:2947` | 31 |
| `No_res_mom` | real | from the Hund rules | Factor (L/2S) on the orbital part of the non resonant magnetic scattering | `lecture.f90:2951` | 31 |
| `Debye` | real, K | 0 | Temperature, between 0 and 10000 | `lecture.f90:2960` | - |
| `No_analyzer` | - | off | Sum over the polarizations of the diffracted beam | `main.f90:745` | 91 |
| `Bormann` | `h k l angle` | off | Bormann effect for this reflection | `main.f90:847` | - |

## Surfaces and 2D diffraction

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Bulk` | as `Crystal` | - | Semi-infinite substrate below the film or the surface | `lecture.f90:2410`, `lecture.f90:155` | 85 |
| `Film` | as `Crystal` | - | 2D film | `lecture.f90:4028`, `lecture.f90:747` | 86 |
| `Film_t` | as `Crystal_t` | - | As `Film`, with the occupancy column | `lecture.f90:4028`, `lecture.f90:747` | - |
| `Film_Cif_file` | file name | - | Film structure from a CIF file | `lecture.f90:4242`, `lecture.f90:834` | 19 |
| `Film_Pdb_file` | file name | - | Film structure from a PDB file | `lecture.f90:4142`, `lecture.f90:974` | 19 |
| `Film_roughness` | real, Å | 0 | Roughness of the film surface, or of the film/cap interface | `lecture.f90:2620` | 87 |
| `Film_shift` | `z` or `x y z [angle]`, Å and degrees | 0 | Position of the film on the substrate, with an optional rotation | `lecture.f90:2624` | 86 |
| `Film_zero` | real | lowest z | New origin along z, in fractions of the cell: it selects the bottom atom of the film | `lecture.f90:2634` | 86 |
| `Surface` | as `Crystal` | - | Surface atoms, on top of the film or of the bulk | `lecture.f90:4028`, `lecture.f90:747` | 85 |
| `Surface_shift` | `z` or `x y z [angle]`, Å | from the lowest z | Position of the surface layer on the layer below | `lecture.f90:2668` | 85 |
| `Bulk_roughness` | real, Å | 0 | Roughness of the bulk surface, or of the bulk/film interface | `lecture.f90:2462` | 87 |
| `Bulk_atom_not_recalculated` | - | off | Keep the potential of the bulk atoms obtained in the bulk step | `lecture.f90:2459` | 92 |
| `Green_bulk` | - | off | Multiple scattering for the bulk, whatever the method for the surface | `lecture.f90:3540` | 92 |
| `No_SCF_bulk` | - | off | No SCF for the bulk | `lecture.f90:3744` | 92 |
| `One_SCF_surf` | - | off | A single SCF from the surface to the first bulk layer | `lecture.f90:4474` | 93 |
| `Cap_layer` | as `Crystal`, `Z x y z [occupancy]` | - | Cap layer on the film | `lecture.f90:2466`, `lecture.f90:181` | 87 |
| `Cap_thickness` | real, Å | - | Thickness of the cap layer | `lecture.f90:2498` | 87 |
| `Cap_shift` | real, Å | sum of the atomic radii | Distance between the film and the cap layer | `lecture.f90:2502` | 87 |
| `Cap_roughness` | real, Å | 0 | Roughness of the cap layer | `lecture.f90:2494` | 87 |
| `Cap_B_iso` | real, Å² | 0 | Debye parameter 8π²⟨u²⟩ of the cap layer | `lecture.f90:2485` | 87 |
| `Cap_U_iso` | real, Å² | 0 | Debye parameter ⟨u²⟩ of the cap layer | `lecture.f90:2489` | 87 |
| `hkl_film` | - | on without `Bulk` | The reflection indexes refer to the film cell | `lecture.f90:2645` | 91 |
| `hkl_int` | - | off | The reflection indexes refer to the interface cell | `lecture.f90:2649` | - |
| `Helmholtz` | `V distance [width]`, eV and Å | - | Potential of a Helmholtz layer above the surface, or of the counter-ions around a molecule. The width is twice the distance if omitted | `lecture.f90:2703` | 38 |
| `Helm_cos` | as `Helmholtz` | - | Helmholtz potential with a cosine shape | `lecture.f90:2703` | 38 |
| `Helm_mix` | as `Helmholtz` | - | Helmholtz potential, parabolic inside the material | `lecture.f90:2703` | 38 |
| `Helm_lin` | as `Helmholtz` | - | Helmholtz potential, linear inside the material | `lecture.f90:2703` | 38 |
| `Counter_atom` | lines `index [x y] distance Z [width] [charge [occupancy]]` | - | Atoms above the surface atom with this index, for example the ions of an electrolyte. x, y, distance and width in Å | `lecture.f90:2530`, `lecture.f90:730` | 92 |
| `Counter_ion` | lines `index [x y] distance charge [width]` | - | Point charges above the surface atom with this index | `lecture.f90:2574`, `lecture.f90:722` | - |
| `Counter_dipole` | lines `index [x y] distance dipole [width]` | - | Dipoles above the surface atom with this index | `lecture.f90:2556`, `lecture.f90:738` | - |
| `Counter_linear` | `[depth]`, Å | 3 | Linear decrease, inside the material, of the potential of the counter-ions and dipoles | `lecture.f90:2592` | - |
| `Delta_z_lin` | real, Å | 3 | Depth of this linear decrease | `lecture.f90:2606` | - |
| `Charge_image` | - | off | Image charge potential above a surface in vacuum | `lecture.f90:2653` | 93 |

## Convolution

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Convolution` | `[Ecent [Elarg [Gamma_max [Gamma_hole [E_cut]]]]]`, eV | `30 30 15` | Lorentzian convolution with an energy dependent width, arctangent model | `convolution.f90:2201` | 63 |
| `E_cut` | real, eV | calculated Fermi energy | Energy below which the states are occupied. Alone, the convolution has a constant width equal to the core hole width | `main.f90:751` | 62 |
| `Ecent` | real, eV | 30 | Centre of the arctangent | `main.f90:805` | 64 |
| `Elarg` | real, eV | 30 | Width of the arctangent | `main.f90:810` | 64 |
| `Gamma_max` | real, eV | 15 | Maximum width of the final states, at high energy | `main.f90:836` | 64 |
| `Gamma_hole` | 1 to 10 reals, eV | tabulated | Core hole width, one value for each edge | `main.f90:820` | 64 |
| `Gaussian` | real, eV | 0 | Width (FWHM) of the Gaussian convolution, for the experimental resolution. Without value: edge energy / 10000 | `convolution.f90:2082` | 65 |
| `Estart` | real, eV | start of the calculation | First energy of the convoluted spectra | `main.f90:815` | 65 |
| `Seah` | `A [Gamma_max [Gamma_hole [E_cut]]]` | `0.2 15` | Width of the final states with the Seah-Dench formula, instead of the arctangent | `convolution.f90:2172` | 64 |
| `Table` | `[E_cut]`, then lines `E width`, eV | - | Width of the final states from a table | `convolution.f90:2241`, `convolution.f90:1866` | 64 |
| `Gamma_fix` | - | on | In the integration, use the width at the energy of the photon | `convolution.f90:2263` | - |
| `Gamma_var` | - | off | In the integration, use the width at the running energy | `convolution.f90:2266` | 64 |
| `Eintmax` | real, eV | no limit | Read the spectra to convolute up to this energy | `convolution.f90:2257` | - |
| `No_extrap` | - | on from the M4 edge | No extrapolation of the spectra at high energy | `convolution.f90:2274` | - |
| `Dec` | - | off | Apply also to `E_cut` the shift of the spectra | `convolution.f90:2270` | 62 |
| `E_step_conv` | `[step]`, eV | first step of the range | Uniform energy step in the convoluted spectra | `convolution.f90:2076` | 66 |
| `S0_2` | real | 1 | Amplitude reduction factor S₀², about 0.8 | `convolution.f90:2294` | 65 |
| `XES` | - | off | Emission spectra (valence to core): keep the occupied states instead of the empty ones | `convolution.f90:2297` | 65 |
| `Selec_core` | list of integers | all | Convolute only the transitions from these core states | `convolution.f90:2300` | 66 |
| `Abs_before` | - | off | Add the absorption of the edges at lower energy, from all the elements | `convolution.f90:1986` | 62 |
| `Abs_B_iso` | `B [shift]`, Å² and eV | 0 | Debye parameter 8π²⟨u²⟩ of the absorber | `convolution.f90:2150` | 66 |
| `Abs_U_iso` | `U [shift]`, Å² and eV | 0 | Debye parameter ⟨u²⟩ of the absorber | `convolution.f90:2160` | 66 |
| `Calculation` | file names, each with an optional line `weight [shift [E_cut]]` | output of the same run | Spectra to convolute and sum | `convolution.f90:1995`, `convolution.f90:1782` | 61 |
| `Cal_tddft` | file names | - | Corresponding TDDFT files | `convolution.f90:2041` | - |
| `Conv_out` | file name | input name + `_conv.txt` | Output file of the convolution | `convolution.f90:2065` | 62 |
| `Directory` | path | - | Directory of the files of `Calculation` | `convolution.f90:2144` | 62 |
| `All_conv` | - | off | Write also the convoluted spectra of each site | `convolution.f90:1989` | 62 |
| `Nxan_lib` | - | off | Accept files with a different number of XANES columns | `convolution.f90:2278` | - |
| `Weight_co` | `[weight]`, then `column column`... | 0.5 | Weighted average between pairs of columns of the convoluted spectra | `convolution.f90:2351`, `convolution.f90:1894` | 70 |
| `Sample_thickness` | real, µm | - | Sample thickness, with `Mat_polar` | `convolution.f90:2310` | 66 |
| `Check_biref` | - | off | Write separately the contributions of birefringence and dichroism, in transmission | `convolution.f90:2169` | 69 |

## Convolution of the diffraction spectra

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Scan` | - | off | Convolute also the azimuthal scans of the same run | `convolution.f90:2134` | 67 |
| `Scan_file` | file names | - | Scan files (`_scan.txt`), when the convolution is run alone | `convolution.f90:2099` | 67 |
| `Scan_conv` | file name | - | Output file of the convoluted scans | `convolution.f90:2138` | 67 |
| `Fprime` | - | off | Write f' and f" | `convolution.f90:2091` | 67 |
| `Fprime_atom` | [level] | 3 | Write f' and f" of the isolated atom in the `_bav.txt` file. It sets the check level of the convolution (index 30) | `main.f90:724` | 68 |
| `Forbidden` | - | off | Remove the Thomson factor f₀ | `convolution.f90:2095` | 67 |
| `Thomson` | `real imaginary` for each reflection | calculated | Impose the non resonant structure factors | `convolution.f90:2282`, `convolution.f90:1887` | 67 |
| `Amplphase` | - | off | Write amplitude and phase of the structure factors | `convolution.f90:1992` | - |
| `Double_cor` | - | off | Double absorption correction, with `Self_abs` or `Full_self_abs` | `convolution.f90:2348` | 68 |
| `Dead_layer` | real, Å | 0 | Thickness of the dead layer at the surface | `convolution.f90:2342` | 68 |
| `Surface_plane` | 3 integers `h k l` | average angles | Surface plane, for the absorption correction | `convolution.f90:2305` | 68 |
| `Circular` | - | off | Intensities for right and left incoming polarization | `main.f90:748` | 69 |
| `Stokes` | lines `S1 S2 S3 [rotation [Bragg]]` | - | Incoming polarization as Stokes parameters, and angles of the analyser in degrees (Bragg angle 45 if omitted, no analyser without angles) | `convolution.f90:2314`, `convolution.f90:1878` | 69 |
| `Stokes_name` | one name per line | - | Column names for the lines of `Stokes` | `convolution.f90:2327` | 69 |
| `Transpose_file` | energies, eV | - | Write the rod scans at these energies, in a `_tr` file | `convolution.f90:2289`, `convolution.f90:1891` | 91 |
| `DAFS_exp_type` | integer, 1 to 4 | 4 | Quantity compared with the data of `DAFS_exp`: 1 intensity, 2 its square root, 3 and 4 the same as difference between Q and -Q | `convolution.f90:2071` | 30 |

## Comparison with the experiment and fit

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Experiment` | file names, each with an optional line of columns | - | Experimental spectra. The line contains the column of the calculated file, or the experimental column followed by the calculated one (2 if omitted). Third value: column to combine; four values: `col weight col weight` | `metric.f90:100` | 71 |
| `File_met` | 1 or 2 file names | - | Compare the spectra of a file with `Experiment`, or those of two files, without a new calculation | `metric.f90:136` | 74 |
| `Gen_shift` | `Emin Emax n`, eV | `0 0 1` | Range and number of the energy shifts between calculation and experiment | `metric.f90:181` | 71 |
| `Emin` | one real, or one per spectrum, eV | common range | Minimum energy of the comparison | `metric.f90:187` | 73 |
| `Emax` | one real, or one per spectrum, eV | common range | Maximum energy of the comparison | `metric.f90:200` | 73 |
| `Kev` | - | off | The energies of the experimental files are in keV | `metric.f90:217` | 73 |
| `Error` | - | off | Weight the spectra with the errors in the third column of the experimental files | `metric.f90:213` | 75 |
| `Rx` | - | off | Use the factor Rx, instead of the metric distance D1, to look for the minimum | `metric.f90:221` | 74 |
| `Rxg` | `[lines of indexes]` | off | As `Rx`, with a common normalization for each group of spectra | `metric.f90:225` | 74 |
| `D2` | - | off | Calculate also the metric distance D2 | `metric.f90:269` | - |
| `Detail` | - | off | Write the detailed results for all the parameters | `metric.f90:272` | - |
| `Metric_out` | file name | output name + `_fit.txt` | Output file of the comparison | `metric.f90:276` | 71 |
| `Fit_out` | file name | as `Metric_out` | Same as `Metric_out` | `metric.f90:276` | - |
| `Parameter` | `Par_name`, then `first last n [index]` | - | Fit parameter, scanned on a grid. The `Par_` words under the same `Parameter` change together. See [Fit parameters](#fit-parameters) | `main.f90:1104`, `main.f90:1150` | 71 |

## Extraction of the azimuthal scans

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Selec_inp` | file name | - | Convoluted scan file | `selec.f90:49` | 77 |
| `Selec_out` | file name | - | Output file | `selec.f90:56` | 77 |
| `Energy` | list, eV | - | Extract the scans at these energies. Not with `Azimuth` | `selec.f90:63` | 77 |
| `Azimuth` | list, degrees | - | Extract the spectra at these azimuths. Not with `Energy` | `selec.f90:112` | 77 |
| `Reflection` | list of indexes | all | Reflections to extract | `selec.f90:87` | 77 |

## Construction of a supercell

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Unit_cell` | cell, then one line per atom | - | Starting cell, as `Crystal`. It must be the last keyword before `End` | `tools.f90:859` | 79 |
| `Mult_cell` | 1 to 3 integers | `1 1 1` | Multiplication along a, b and c. The result is written in `Filout` | `tools.f90:818` | 79 |
| `Surf_cell` | `[na nb] thickness`, Å | - | Cell for a surface, with this thickness | `tools.f90:835` | - |
| `Mat_mul` | 3 lines of 3 reals | - | New axes, in the basis of the starting cell. The manual calls it `Mat_cul`, which is not accepted | `tools.f90:824` | 79 |
| `Cub_hexa` | - | off | From a cubic to a hexagonal cell with the c axis along (1, 1, 1) | `tools.f90:832` | 79 |
| `Atomic_nu` | list of Z | - | Atomic number of each atom type, when the first column of `Unit_cell` is an index | `tools.f90:846` | 79 |

## FDMX extension

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `FDMX` | - | off | Extended range (EXAFS) calculation, with radius and grid changing with the energy, thermal and inelastic effects and background | `main.f90:918` | 81 |
| `FDMX_proc` | - | off | Only the FDMX processing, on the output of a previous calculation | `main.f90:920` | 81 |
| `IMFPin` | file name | tabulated or estimated | Inelastic mean free path of the photoelectron, columns `E` (eV) and value (Å) | `main.f90:887` | 82 |
| `ELFin` | file name | - | Optical energy loss function, to calculate the inelastic mean free path | `main.f90:891` | 82 |
| `Mermin` | integer | 0 | Model for `ELFin`: 0 Lindhard, 1 Mermin (recommended), more: self-consistent iterations | `main.f90:915` | 83 |
| `noIMFP` | - | off | No effect of the photoelectron lifetime | `main.f90:930` | 83 |
| `Tmeas` | real, K | 0 | Temperature of the measurement | `main.f90:903` | 83 |
| `TDebye` | real, K | - | Debye temperature | `main.f90:899` | 83 |
| `DWfactor` | real, Å | calculated | Effective Debye-Waller factor | `main.f90:895` | 83 |
| `noDW` | - | off | No thermal effects | `main.f90:928` | 83 |
| `noHole` | - | off | No core hole width in FDMX | `main.f90:926` | 82 |
| `noBG` | - | off | No background absorption from the other edges. Needed at the edges other than K | `main.f90:924` | 84 |
| `Victoreen` | 2 reals `A B` | - | Background correction A(E₀/E)³ + B(E₀/E)⁴ | `main.f90:911` | 84 |
| `Expntl` | 2 reals `A B` | - | Background correction A exp(-(E-E₀)/B) | `main.f90:907` | 84 |
| `cm2g` | - | off | Output in cm²/g instead of Mbarn | `main.f90:922` | 84 |

## Not used in this version

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Bond` | - | - | No meaning found in the source | `main.f90:350` | - |
| `Numerov` | - | - | No meaning found in the source | `main.f90:369` | - |
| `Lmax_pot` | - | - | The value is given under `Full_potential` | `main.f90:364` | - |

## Read by the calculation but not in the lists

These keywords are not in the lists of `main.f90`, but the calculation part reads them. They work **only after another
keyword of the calculation** (for example after `Radius` or after the list of the atoms). After a keyword of the
convolution the program stops. `Only_indirect`, above, has the same problem: it is declared with a capital letter
(`main.f90:370`), so it is never found in the list.

| Keyword | Values | Default | Description | Source | Page |
|---|---|---|---|---|---|
| `Interface` | as `Crystal` | - | Atoms of the interface between the bulk and the film | `lecture.f90:4028`, `lecture.f90:747` | 86 |
| `Inter_shift` | `z` or `x y z [angle]`, Å | from the lowest z | Position of the interface on the bulk | `lecture.f90:2656` | 87 |
| `Film_thickness` | real, Å | one cell | Thickness of the film | `lecture.f90:2638` | 86 |
| `hkl_sur` | - | off | Same as `hkl_film` | `lecture.f90:2645` | - |
| `Lmaxso_max` | integer | no limit | Maximum value of l in the outer sphere, see `Lmaxso` | `lecture.f90:3679` | 57 |
| `Renorm` | - | on | Normalize the atomic radial functions, also with `Optic` or `No_renorm` | `lecture.f90:2944` | - |
| `E1SP` | - | off | Dipole/spin-position component, one of the two of `Dip_rel` | `lecture.f90:3099` | - |
| `SPSP` | - | off | Spin-position/spin-position component, one of the two of `Dip_rel` | `lecture.f90:3117` | - |
| `Phi_0` | real, degrees | 0 | Azimuth in the orientation matrix | `lecture.f90:3444` | - |
| `Flapw_s_n` | as `Flapw_s` | - | Read as `Flapw_s` | `lecture.f90:3701`, `lecture.f90:1038` | - |

## Listed but not usable

- `Bond`, `Numerov`, `Lmax_pot` and `M1M2` are declared in the lists, but no part of the program reads them: FDMNES
  stops with "Line not understood in the indata file".
- `noHole` is replaced by `Nonexc` before it is read (`main.f90:2070`), so the FDMX option of the manual (page 82) is
  never set and the core hole is removed from the calculation instead.
- `BSC_SCF` is read but has no effect.

## Fit parameters

Used under `Parameter`, as `Par_` followed by the name: `first last n [index]`. They are declared in `main.f90:393`.

| Name | Index | Description |
|---|---|---|
| `Par_ecent`, `Par_elarg`, `Par_gamma_max`, `Par_gamma_hole`, `Par_e_cut` (`Par_efermi`), `Par_gauss` | - | Values of the convolution, as the keywords |
| `Par_aseah` | - | Parameter A of `Seah`. `Par_bseah` is accepted, but it has no effect |
| `Par_abs_u_iso` | - | Mean square displacement of the absorber |
| `Par_shift`, `Par_weight` | file | Energy shift and weight of a file of `Calculation` |
| `Par_weight_co` | - | Weight of `Weight_co` |
| `Par_a`, `Par_b`, `Par_c`, `Par_abc` | - | Expansion of the cell, in % |
| `Par_anga`, `Par_angb`, `Par_angc` | - | Angles of the cell |
| `Par_posx`, `Par_posy`, `Par_posz` | atom | Position of an atom |
| `Par_dposx`, `Par_dposy`, `Par_dposz` | atom | Displacement of an atom from its original position |
| `Par_theta`, `Par_phi` | atom | Position of an atom, in spherical or cylindrical coordinates |
| `Par_occup` | atom | Occupancy of an atom |
| `Par_poporb` | orbital | Population of an orbital of `Atom` or `Atom_conf` |
| `Par_v_helm`, `Par_delta_hel`, `Par_width_hel` | - | Potential, distance and width of `Helmholtz` |
| `Par_cion_x`, `_y`, `_z`, `_ch`, `_w` | counter-ion | Position, charge and width of a `Counter_ion` |
| `Par_cdip_x`, `_y`, `_z`, `_m`, `_w` | dipole | Position, dipole moment and width of a `Counter_dipole` |

## Check levels

Order of the 30 values of `Check`, each one from 0 (nothing) to 4. The names are those of the routines.

| | | | | |
|---|---|---|---|---|
| 1 Lecture | 2 Atom, Dirac | 3 Symsite | 4 Init_run | 5 Agregat |
| 6 Polarization | 7 Atom_selec | 8 Etafin | 9 Reseau | 10 Potato |
| 11 Orbval | 12 Pot0 | 13 Potentiel | 14 Enrgseuil | 15 Ylm |
| 16 Potex | 17 - | 18 Sphere | 19 Mat, MSM | 20 Tenseur |
| 21 Coabs | 22 TDDFT Sphere | 23 TDDFT Kernel | 24 TDDFT Chi_0 | 25 TDDFT Chi |
| 26 Hubbard | 27 SCF | 28 State | 29 Optic, RIXS | 30 Convolution |

## Other accepted names

Function `Traduction` (`main.f90:1882`). The names are compared after the cut to 9 characters, so for example `Polarization` is read as `polarizat`. The names `Ec_min`, `Ek_min` (for `E_out_min`) and `Epsii_tot` (for `Core_energy_tot`), with the similar ones, are in the source but cannot work, because they are written with a capital letter.

| Keyword | Other names |
|---|---|
| `Absorber` | `iabsorbeu` `absorbor` `assorbito` |
| `Adimp` | `interpoin` `inter_poi` |
| `All_conv` | `conv_all` |
| `All_nrixs` | `allnrixs` `allnrix` `allxraman` `all_xrama` |
| `Allsite` | `all_site` |
| `Amplphase` | `ampl_phas` `phaseampl` `phase` |
| `Ang_spin` | `angspin` `spin_ang` |
| `Atom` | `atome` `atomes` `atoms` `atomo` `atomi` |
| `Atom_B_iso` | `temperatu` |
| `Axe_spin` | `axespin` `axis_spin` `spin_axes` |
| `Base_comp` | `basecomp` |
| `Base_reel` | `basereel` `real_basi` `real_base` |
| `Bormann` | `borman` |
| `Cap_U_iso` | `cap_disor` |
| `Cartesian` | `cartesien` |
| `Center` | `centre` |
| `Center_abs` | `centre_ab` `centreabs` `centerabs` |
| `Charge_image` | `image_cha` `image_pot` |
| `Check` | `icheck` |
| `Check_all` | `checkall` `allcheck` `all_check` |
| `Check_coabs` | `checkcoab` |
| `Check_mat` | `checkmat` |
| `Check_pot` | `checkpot` |
| `Check_sph` | `checksph` `checksphe` |
| `Chfree` | `chlibre` `ch_free` `chlib` `freech` `free_char` `free_ch` `charge_fr` `chargefre` |
| `Cif_file` | `cristal_c` `crystal_c` `ciffile` |
| `Circular` | `circulair` |
| `Convolution` | `arc` |
| `COOP` | `coop_atom` `atom_coop` |
| `COOP_dist` | `dist_coop` |
| `COOP_z_axis` | `coop_z_fi` `coop_fixe` |
| `Core_resolved` | `spinresol` `coreresol` |
| `Counter_dipole` | `counterdi` `conter_di` `conterdip` `contredip` `contre_di` |
| `Counter_ion` | `counterio` `conter_io` `conterion` `contreion` `contre_io` |
| `Crystal` | `crist` `cryst` `cristallo` `cristal` |
| `D_max_pot` | `dmaxpot` `dmax_pot` `d_maxpot` `distmaxpo` `dist_maxp` |
| `DAFS` | `dafsscan` `dafscan` `rxs` `rxd` |
| `DAFS_2D` | `rxs_2d` `rxd_2d` `dafs_surf` `rxs_surfa` `rxd_surfa` |
| `DAFS_exp` | `rxs_bio` `rxd_bio` `rxsbio` `rxdbio` `dafsbio` `rxs_exp` `rxd_exp` |
| `Delta_E_conv` | `converge` `deltae` `delta_en` `delta_e_s` |
| `Density` | `state_den` `statedens` `densite` |
| `Density_all` | `stateall` `state_all` `densityal` |
| `Dilatorb` | `dilat` `dilatati` `dilat_or` |
| `Dip_rel` | `dip_relat` `spin_pos` `spin_posi` |
| `Dipmag` | `magdip` `dip_mag` `mag_dip` |
| `Dyn_g` | `dynamical` |
| `E1E1` | `dipole` |
| `E1E3` | `e3e1` |
| `E_cut` | `ecut` `e_cut_imp` `ecut_imp` `ecutimp` `e_cutimp` `e_fermi` `efermi` |
| `E_out_min` | `eclie` `delta_e_o` `etatlie` `delta_v_o` |
| `Ecent` | `e_cent` `ecenter` `ecentre` `e_center` `e_centre` |
| `Edge` | `seuil` `threshold` `soglia` |
| `Eimag` | `potimag` `e_imag` |
| `Elarg` | `elarge` `e_large` `ewidth` `e_width` |
| `Eloss_max` | `e_loss_ma` `elossmax` `e_lossmax` |
| `Energpho` | `enrgphot` `ephoton` |
| `Epsii` | `enrgpsii` `epsiia` `ecore` `e_core` `e_psii` |
| `Estart` | `e_start` |
| `Extract` | `extractio` |
| `File_in` | `filein` `filin` |
| `Filout` | `fileout` `file_out` |
| `Flapw` | `lapw` `wien` |
| `Flapw_r` | `lapw_r` `wien_r` `flapw_rec` `lapw_recu` `wien_recu` |
| `Flapw_s` | `lapw_s` `wien_s` `flapw_sau` `lapw_sauv` `wien_sauv` `flapw_sav` `lapw_save` `wien_save` |
| `Fprime` | `fprim` |
| `Fprime_atom` | `fprim_ato` `fprimatom` `fprimeato` |
| `Gaussian` | `resolutio` `gaus` `gauss` |
| `Green_bulk` | `greenbulk` `bulk_gree` `bulkgreen` |
| `Harm_tess` | `harmo_tes` `harm_real` `harmo_rea` `harmo_ree` `harm_reel` `real_harm` |
| `Hedin` | `hedin_lun` `hedinlund` |
| `Helmholtz` | `helm` `helmoltz` `helmhotz` `helmotz` `helmolz` |
| `Hubbard` | `hubard` |
| `Lmax` | `lmaxat` `lmaxat0` `lmax_at` `lmax_atom` |
| `Lmax_nrixs` | `lmaxnrixs` `lmax_xram` `lmaxxrama` |
| `Lmaxso` | `lmaxso0` `lmax_so` `lmax_sor` `lmaxsort` |
| `Lminus1` | `lmoins1` |
| `Lquaimp` | `lquadimp` |
| `M1M1` | `m1_m1` |
| `M1M2` | `m1_m2` `m2m1` `m2_m1` |
| `Magnetism` | `magnetiqu` `magnetic` |
| `Memory_save` | `biologie` `biology` `save_memo` `savememor` `memorysav` |
| `Molecule` | `molec` `molecola` |
| `Muffintin` | `muffin_ti` |
| `N_self` | `n_scf` `nself` `nscf` |
| `No_analyzer` | `no_analys` `noanalyzo` `noanalyze` `noanalyso` `noanalyse` |
| `No_core_resolved` | `not_core_` `not_corer` `notcorere` `notcorer_` `no_corere` `nocoreres` `nocore_re` |
| `No_E1E1` | `notdipole` `nondipole` `nodipole` `no_dipole` `noe1e1` |
| `No_E1E2` | `no_dipqua` `nodipquad` `nondipqua` `noe1e2` |
| `No_E1E3` | `noe1e3` `noe3e1` `no_e3e1` |
| `No_E2E2` | `noe2e2` |
| `No_extrap` | `noextrap` |
| `No_Fermi` | `nofermi` |
| `No_SCF_bulk` | `noscf_bul` `no_scfbul` `noscfbulk` `no_self_b` |
| `Nonexc` | `non_exc` `nonexcite` `non_excit` `no_hole` `nohole` |
| `Nonrelat` | `nonrelati` |
| `Normaltau` | `normal_ta` |
| `Not_eneg` | `noteneg` |
| `Nrato` | `nrato_dir` `nratodira` `nr_ato` |
| `NRIXS` | `nixs` `xraman` `xramman` `ramanx` `rammanx` |
| `Octupole` | `dipole_oc` `dip_oct` |
| `Optic` | `optics` `optique` |
| `Overad` | `overrad` |
| `P_self` | `p_self0` `pself` `pself0` `p0_self` `p_scf` `p0_scf` `pscf` `pscf0` `p0scf` |
| `Pdb_file` | `cristal_p` `crystal_p` `pdbfile` |
| `PointGroup` | `sym` `point_gro` |
| `Polarize` | `polarise` `polarised` `polarisat` `polarizat` `polar` |
| `Quadrupole` | `quadripol` |
| `R_self` | `r_selfcon` `rself` `rselfcons` `r_scf` `rscf` |
| `Radius` | `rayon` `rsort` `rsorte` `raggio` |
| `Range` | `gamme` |
| `Rangel` | `gammel` |
| `Rcharge` | `rchimp` |
| `Rcharge_Z` | `rchimp_z` `z_rcharge` |
| `Readfast` | `read_fast` |
| `Reflection` | `reflexion` |
| `Relativism` | `relat` |
| `Rionic` | `r_ionic` `z_rionic` `z_r_ionic` |
| `RIXS_energy` | `energ_rix` `energ_in_` `ener_rixs` `rixs_rang` `range_rix` |
| `RIXS_only` | `only_rixs` |
| `Rmtg` | `rmtimp` `rmt_imp` `rmtgimp` `rmtg_imp` |
| `Rmtg_Z` | `z_rmtg` `zrmtg` `rmtgz` |
| `Rmtv0` | `rmtvo` |
| `RPA` | `rpa_lf` |
| `Rx` | `fit_rx` |
| `S0_2` | `s02` `so2` `so_2` |
| `Scan_conv` | `scan_out` `scanout` `scanconv` |
| `SCF` | `selfcons` `self_cons` |
| `SCF_exc` | `selfexc` `self_exc` `scfexc` |
| `SCF_non_exc` | `selfnonex` `self_non_` `self_none` `scfnonexc` `scf_nonex` `scf_nohol` `scf_no_ho` |
| `SCF_smooth` | `smouth_sc` `smouth_se` |
| `SCF_step` | `step_scf` `pas_scf` |
| `Screening` | `ecrantage` |
| `Seah` | `seah_denc` |
| `Selec_core` | `select_co` `selectcor` `seleccore` `sel_core` `selcore` |
| `Selec_inp` | `select_in` `selec_in` `selecin` `selecinp` `selec_ind` |
| `Selec_out` | `select_ou` `selecout` `selec_ou` |
| `Self_abs` | `selfabsor` `self_abso` `selfabs` |
| `Shift_core` | `shift_eps` `shift_e_c` `core_shif` |
| `Solsing` | `singsol` `solsing_o` |
| `Sphere_all` | `sphere_si` |
| `Spinorbit` | `spin_orbi` |
| `Step_azim` | `stepazim` `stepazimu` `azim_step` |
| `Stokes` | `stoke` |
| `Stokes_name` | `stokesnam` `stokename` `stoke_nam` |
| `Symmol` | `sym_mol` |
| `TDDFT` | `xcorr` `tdlda` `td_lda` `td_dft` |
| `Test_case` | `as_before` |
| `Test_dist_min` | `testdistm` `dist_min` `distmin` `distamin` |
| `Theta_2theta` | `theta_two` |
| `Theta_in` | `theta_i` `teta_i` `teta_in` `theta-i` `theta-in` `teta-i` `teta-in` |
| `Two_theta` | `2_theta` `2_teta` `two_teta` `two-theta` `two-teta` `2theta` `2teta` `twotheta` `twoteta` |
| `V0imp` | `voimp` `v0bdcfim` `vmoyf` `korigimp` |
| `Vmax` | `v_intmax` `v_max` |
| `Xalpha` | `xalfa` `alfpot` |
| `XES` | `photoemis` `photo` |
| `Ylm_comp` | `ylm_compl` `ylmcomp` `ylmcomple` `harmo_com` `harmocomp` |
| `Z_absorber` | `zabsorber` `zabsorbeu` `numatabs` `numat_abs` |

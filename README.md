# Diamonty

A nitrogen atom next to a missing carbon turns diamond into a qubit that
works at room temperature and is read out with a laser. This project uses
DFT (VASP) to show why.

First, bulk diamond, to test the method. PBE and HSE06 both get the lattice
constant within 0.6%, but only HSE06 gets the band gap (5.37 eV vs. 5.47 eV
measured; PBE gives 4.16 eV). Then the defect. Out of six charge states,
NV⁻ is the stable one for any Fermi level above 2.64 eV, which is where
nitrogen-doped diamond sits. Its in-gap levels hold two unpaired electrons,
a spin triplet. Lifting one electron to the next level gives a zero-phonon
line of 2.23 eV (557 nm; 637 nm measured), in visible light.

**A stable charge, a spin to store information and a visible-light
transition to read it: that is a room-temperature qubit.**

> **Status: finished.** The full study, from bulk diamond to the NV⁻ center,
> is summarized in the poster below.

[![Diamonty poster: Trapping Light in Diamond — The NV Center as a Room-Temperature Qubit](poster/diamonty_poster_preview.png)](poster/diamonty_poster.pdf)

*Click the image for the full-resolution PDF ([`poster/diamonty_poster.pdf`](poster/diamonty_poster.pdf)).*

## Why a defect in diamond can be a qubit

Superconducting qubits only work close to absolute zero, which makes them
expensive and hard to scale. Point defects in wide-gap crystals are a
room-temperature alternative. In the NV center, a nitrogen atom replaces a
carbon and the carbon next to it is missing. The defect traps electrons in
states deep inside diamond's 5.5 eV gap, where they are cut off from the
host crystal. Their spin can be set and read out with green light.

A calculation of the defect can only be trusted if it gets the perfect
crystal right first. So the project has two parts: bulk diamond first, then
the NV center.

## Part 1: Getting perfect diamond right

### Converging the calculation: 500 eV cutoff and a 10×10×10 mesh

We converged the plane-wave cutoff (ENCUT) and the k-point density on the
total energy. Then we used the same settings for both functionals, so the
differences between PBE and HSE06 come from the functional alone.

| Setting | Value |
|---|---|
| Code | VASP 6.x (PAW method) |
| Pseudopotential | PAW_PBE (C), the same for both functionals |
| Functionals | PBE (GGA) and HSE06 (screened hybrid, 25% exact exchange) |
| ENCUT | 500 eV (production), converged to < 1 meV/atom |
| k-mesh | 10×10×10 Γ-centered (production) |
| Crystal | Diamond, Fd3̄m, 2 atoms per primitive cell |

### Both functionals get the lattice constant within 1%

| Functional | a (Å) | Deviation from exp. |
|---|---|---|
| PBE | 3.574 | +0.19% |
| HSE06 | 3.548 | −0.53% |
| Experiment | 3.567 | — |

PBE overestimates the lattice constant slightly, which is typical of GGA.
HSE06 underestimates it slightly. Both are within 1% of experiment, which is
excellent for DFT.

### Only HSE06 gets the band gap

| Functional | E_g (eV) | Deviation from exp. |
|---|---|---|
| PBE | 4.16 | −24.0% |
| HSE06 | 5.37 | −1.8% |
| Experiment | 5.47 | — |

This is the well-known *GGA band gap problem*: PBE underestimates the
indirect gap by almost a quarter. HSE06 recovers it almost exactly, because
its 25% of exact Hartree-Fock exchange cancels most of the self-interaction
error of semi-local functionals.

### The density of states has the same shape with both functionals

Both functionals give the same picture: a clear gap at the Fermi level, the
valence band centered around −5 eV and the conduction band above +5 eV. Only
the *width* of the gap changes.

### The s/p bonding character does not depend on the functional

Integrated orbital weights from PROCAR (lm-decomposed, PAW sphere):

| Orbital | PBE | HSE06 |
|---|---|---|
| s | 0.83 | 0.84 |
| p | 1.74 | 1.76 |
| s/p ratio | 0.48 | 0.48 |

The two carbon atoms in the primitive cell are equivalent by symmetry and
give the same projections. The s/p ratio shows mixed *sp* bonding in the
occupied bands. This orbital makeup is **the same with both functionals**:
the character of the bonds is robust even when the gap is not.

### What carries over to the defect: PBE for geometry, HSE06 for electrons

Structural properties are cheap and reliable with GGA. Electronic
properties, especially band gaps, need a hybrid functional. For the NV
center this means:

- **PBE** is enough for convergence tests and for relaxing the geometry.
- **HSE06** (or better) is needed for defect levels, optical transitions and
  spin properties.

The workflow is to converge and relax with PBE, then compute the electronic
properties with HSE06 on the PBE geometry.

## Part 2: Building the NV center and finding out what it does

### Putting the defect in a supercell

We replaced one carbon in a diamond supercell with nitrogen and removed the
neighboring carbon. We also checked how the formation energy changes with
the size of the supercell.

### NV⁻ is the stable charge state in nitrogen-doped diamond

The formation energy of the defect in charge state q is

E_f(q) = E_def(q) − E_perf − Σᵢ nᵢμᵢ + q(E_VBM + E_F) + E_corr

The terms are, in order: the total energies of the defect and perfect
cells, the chemical potentials of the atoms added or removed, the electron
reservoir at Fermi level E_F, and a finite-size charge correction. We
computed it for q = −3 … +2.

- The most stable state is NV⁺ below E_F = 0.98 eV, NV⁰ between 0.98 and
  2.64 eV, and **NV⁻ above 2.64 eV**.
- Transition levels: ε(+/0) = 0.98 eV and ε(0/−) = 2.64 eV.
- Nitrogen-doped diamond has its Fermi level in the NV⁻ range, so NV⁻ is the
  charge state found in real samples.

### Symmetry splits the dangling bonds into a₁ and e states

The defect has C₃ᵥ symmetry: a 120° rotation about the N–vacancy axis maps
the three carbon dangling bonds onto each other. Together with the nitrogen
lone pair, they form two a₁ levels and a doubly degenerate e pair. One a₁
sinks into the valence band and is always filled. The other a₁ and the e
pair sit in the gap, and these are the states that matter. In NV⁻ the e pair
holds two unpaired electrons with parallel spins, which gives the
**spin-triplet (S = 1) ground state** that makes the qubit.

### A 2.23 eV zero-phonon line puts the readout in visible light

We used ΔSCF to put the defect in its excited state: one spin-down electron
moves from the filled in-gap a₁ level to the e level, which is the
³A₂ → ³E transition. The zero-phonon line is the total-energy difference
between the excited and the ground state:

| | ZPL (eV) | Wavelength |
|---|---|---|
| This work (ΔSCF) | 2.23 | ≈ 557 nm |
| Experiment | 1.945 | 637 nm |

The computed line is 0.29 eV too high, but it is still in the visible range.
That confirms the NV⁻ transition can be driven with visible light, which is
what optical spin readout relies on.

## Next: how long does the spin stay coherent?

A qubit is only useful while its spin keeps its state. The natural next step
is to compute the spin coherence time of NV⁻.

## Where everything lives

- **`poster/`**: the poster as a PDF, its SVG source and the preview image.
- **`slides/`**: a Touying/Typst talk (`main.typ` → `main.pdf`). It covers
  Kohn-Sham theory, pseudopotentials, the SCF cycle, why ENCUT and k-points
  matter, and the PBE vs HSE06 comparison for every bulk property.
- **`src/`**: Python scripts (pymatgen, numpy, matplotlib) that parse the
  VASP output and make the figures. `diamonty.py` holds the analysis:
  convergence, DOS/LDOS, band structure, formation energies, defect levels,
  spin states and ZPL. `main.py` chooses what to run, and `constants.py`
  sets the data paths.
- **Raw VASP output** (OUTCAR, DOSCAR, PROCAR, EIGENVAL, CONTCAR,
  vasprun.xml) is not in git. The scripts expect the bulk runs under `data/`
  and the NV runs in a sibling `../diamonty/` folder.

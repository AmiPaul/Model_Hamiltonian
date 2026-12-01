<div align="center">

# Model Hamiltonian

<img width="843" height="423" alt="image" src="https://github.com/user-attachments/assets/45307ed2-9d8c-4884-93c6-b11ff923d885" />
</div>

## Overview

This repository contains Fortran programs and trajectory data for studying vibrational energy transfer in hydrogen-bonded systems. The model includes a donor (D), an acceptor (A), and a hydrogen-bond coordinate (HB). It can be used to examine how coupling between these modes affects energy flow after excitation of the donor or acceptor.

## Repository contents

| Folder | Contents |
| --- | --- |
| [Phenol-dimer system](Phenol-dimer%20system/) | Fortran source and trajectory/power data for the phenol-dimer system. |
| [CYS-SFN system](CYS-SFN%20system/) | Fortran source and trajectory/power data for the CYS-SFN system. |

Each system folder contains:

- `model-ham.f` and `power-spec.f`: Fortran source files.
- `traj_*.dat`: trajectory, energy/current, and related time-series data.
- `Q_power_A.dat` and `Q_power_D.dat`: power data associated with the acceptor (A) and donor (D).

The exact columns and units for the data files should be documented alongside the data or in the accompanying publication.

## Model

The model describes vibrational energy transfer with a reduced three-mode Hamiltonian:

- Hydrogen-bond donor (D)
- Hydrogen-bond acceptor (A)
- Hydrogen-bond coordinate (HB)

The Hamiltonian is expressed as

**H = H<sub>D</sub> + H<sub>A</sub> + H<sub>HB</sub> + H<sub>coup</sub>**

Each mode is represented by a Morse oscillator. The coupling Hamiltonian includes bilinear and cubic donor–acceptor interactions, plus linear and quadratic donor/acceptor–HB couplings. These terms describe anharmonic interactions that can contribute to intramolecular vibrational energy redistribution, vibrational predissociation, and energy transfer among the modes.

Mode-specific energy currents are calculated from the coupling Hamiltonian as

<p align="center">
<b>J<sub>i</sub> = dE<sub>i</sub>/dt = -q̇<sub>i</sub> ∂H<sub>coup</sub>/∂q<sub>i</sub></b>
</p>

## Simulation details

The README's model description reports the following trajectory settings:

- Trajectory length: 3 ps
- Time step: 0.2 fs
- Number of trajectories: 200
- Initial excitation: OH donor or OH acceptor stretch

The Fortran source comments specify coordinates in Å, momenta in amu·Å/ps, and forces in kcal/mol/Å. See the source files for the system-specific parameters and implementation details.

## Citation

Please cite the accompanying publication describing the Hamiltonian, energy-current expressions, and parameterization. Add the full reference here when its citation details are available.

# Li_sv: optB88-vdW lithium reference (-0.9778 eV/atom)

Two runs of 2026-03-04 (VASP 6.5.1, Li_sv PAW, one-atom BCC cell, Gamma-centered 17x17x17 k-mesh,
optB88-vdW: `GGA = BO`, `PARAM1 = 0.1833333333`, `PARAM2 = 0.22`, `LUSE_VDW = .TRUE.`, `AGGAC = 0.0`):

- `relax/`: cell relaxation (`ISIF = 3`, `SIGMA = 0.2`), three ionic steps, converged.
- `static/`: single point on the relaxed cell (`SIGMA = 0.1`, `EDIFF = 1E-7`), started from the
  wavefunctions and charge density of `relax/` (`ISTART = 1`, `ICHARG = 1`). Free energy
  -0.97781496 eV, energy(sigma->0) -0.97780971 eV. This is the -0.9778 eV/atom lithium reference
  used with the optB88-vdW cathode runs.

The original input files of these two runs were not kept. The files here were put back from the
records of the runs themselves:

- `INCAR`: the tags echoed in the header of each OUTCAR, in the order printed there.
- `KPOINTS`: the mesh recorded in each OUTCAR and vasprun.xml.
- `relax/POSCAR`: the starting cell recorded in the relax OUTCAR and vasprun.xml (the JVASP-913
  cell, given to six decimals).
- `static/POSCAR`: a copy of `../Li_sv_PBE/POSCAR`, the relaxed cell at full precision. It agrees
  with the lattice printed in the static OUTCAR to all nine printed decimals and with the final
  cell of `relax/`.
- `POTCAR_spec`: the PAW named in each OUTCAR (`PAW_PBE Li_sv 10Sep2004`).

Notes for a rerun. The WAVECAR and CHGCAR of `relax/` are not in the repository; without them the
`static/` run starts from scratch and should reach the same energy within the convergence
threshold. Both runs used the VASP defaults for `LASPH` and `ISYM`, whereas the later reference
runs in `../Li_sv_PBE/`, `../Li_sv_optB88vdW/` and `../Li_sv_optPBEvdW/` set `LASPH = .TRUE.` and
`ISYM = 0`. The independent relaxation in `../Li_sv_optB88vdW/`, with those settings, gives
-0.97791 eV/atom, within 0.2 meV of the value here.

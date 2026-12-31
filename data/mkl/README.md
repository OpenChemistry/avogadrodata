# Molekel (MKL) files from ORCA

Each pair was written by `orca_2mkl` (ORCA 6.1.0 unless noted) from one calculation:
`orca_2mkl <name>` for the `.mkl` file and `orca_2mkl <name> -molden` for the
`.molden` file, both gzipped. The `.inp` files are the ORCA inputs.

- `n2-b3lyp-ccpvqz`: N2, restricted B3LYP/cc-pVQZ (spherical d, f and g),
  same geometry as `../qtaim/n2-b3lyp-ccpvqz/`. Not the calculation behind
  that directory's Molden file (the settings differ), so it is compared with
  its own Molden file rather than with `reference-points.json`.
- `ch2-uhf-ccpvtz`: triplet CH2, UHF/cc-pVTZ, so there are `$COEFF_BETA` and
  `$OCC_BETA` sections.
- `hi-rhf-def2tzvp` (ORCA 7.0.0): HI, RHF/def2-TZVP. Iodine has an effective
  core potential, so there are 26 electrons, not 54.
- `ch2-rohf-ccpvtz` (ORCA 7.0.0): triplet CH2, ROHF/cc-pVTZ. One set of
  orbitals, with occupations of 2, 1 and 0.
- `h2o-casscf-ccpvdz` (ORCA 7.0.0): water, CASSCF(4,4)/cc-pVDZ. One set of
  orbitals, with fractional occupations.

The MO coefficients of the `.mkl` and `.molden` file of a pair agree to the
printed precision, in the same order and with the same signs.

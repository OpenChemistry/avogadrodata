# Molekel (MKL) files from ORCA

Each pair was written by `orca_2mkl` (ORCA 6.1.0) from one calculation:
`orca_2mkl <name>` for the `.mkl` file and `orca_2mkl <name> -molden` for the
`.molden` file, both gzipped. The `.inp` files are the ORCA inputs.

- `n2-b3lyp-ccpvqz`: N2, restricted B3LYP/cc-pVQZ (spherical d, f and g),
  same geometry as `../qtaim/n2-b3lyp-ccpvqz/`. Not the calculation behind
  that directory's Molden file (the settings differ), so it is compared with
  its own Molden file rather than with `reference-points.json`.
- `ch2-uhf-ccpvtz`: triplet CH2, UHF/cc-pVTZ, so there are `$COEFF_BETA` and
  `$OCC_BETA` sections.

The MO coefficients of the `.mkl` and `.molden` file of a pair agree to the
printed precision, in the same order and with the same signs.

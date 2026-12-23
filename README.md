# Stress of charged periodic cells with GAPW in CP2K

Tests of the analytical stress tensor of charged periodic cells with `METHOD GAPW`: with Hartree-Fock exchange (HF, PBE0) and in later steps of molecular dynamics (also PBE).

In a charged periodic cell, CP2K adds a uniform neutralising background charge. With GAPW, the energy of the one-centre densities in this background is proportional to charge/volume and gives a contribution to the stress. The current CP2K master (22 December 2026, commit 2f04891c6)

1. leaves this contribution out when Hartree-Fock exchange is used,
2. adds it in every SCF step from the second geometry on when no Hartree-Fock exchange is used,
3. does not stop for low-spin ROKS and explicit-orbital SIC with Hartree-Fock exchange, although their stress is not implemented,
4. leaves out the exchange-correlation stress of the kinetic energy functional in the Kim-Gordon method when Hartree-Fock exchange is used.

## Test set

The set was fixed before the first run; the molecular dynamics runs were added when error 2 was found, the Kim-Gordon runs when error 4 was suspected from reading the code. No case was removed.

- Ten systems in small cells: LiHe⁺, H₃⁺, H₃⁻, BeHe²⁺, OH⁻, Li⁺ + HeH (doublet), LiH⁻ (doublet), and the neutral cells LiH, H₂O, LiHe (doublet); each with HF, PBE0 and PBE, at the Γ point (four-centre exchange) and with `3x3x2` k-points (RI-RS exchange).
- Four-centre exchange with `2x2x2` k-points and ADMM (LiHe⁺, LiH⁻, LiH), ADMM at the Γ point (LiHe⁺, LiH), GPW with pseudopotentials (H₃⁺, H₃⁻).
- Low-spin ROKS (H₂) and explicit-orbital SIC (H₃) with PBE0 and PBE.
- Kim-Gordon method with GPW (three H₂ molecules in 4 x 4 x 12 Å, two in 5 x 5 x 8 Å) with PBE0 and PBE.
- Half the finite-difference displacement for BeHe²⁺: the remaining 0.02 meV come from the finite differences; PBE alone has the same deviation.
- Molecular dynamics with a time step of 1e-6 fs at 0 K for LiHe⁺, H₃⁻ and LiH: the atoms practically do not move, so the stress must be the same in all steps.

Seven inputs did not converge with the first SCF settings, in both builds. H₃⁻, LiH⁻ and LiHe (doublet) with HF now use the orbital transformation method, Li⁺ + HeH with PBE0 at Γ uses `EPS_SCF 1.0E-7`. The three four-centre k-point inputs needed ADMM.

## Files

`make_inputs.py` writes all inputs `runs/<case>/in.inp`. `run_master.out.gz` is the output of the current CP2K master, `run_fix.out.gz` that of the pull request. `python3 table.py` prints the tables below (CP2K prints the virial in Ha; 1 Ha = 27211.386 meV).

## All test cases

### Virial: largest |finite difference - analytical value| (meV)

| case | the current CP2K master | this pull request |
|---|---|---|
| `BeHe_2plus_HF_gamma` | 30.6442 | 0.0206 |
| `BeHe_2plus_HF_kpoints` | 30.6426 | 0.0206 |
| `BeHe_2plus_PBE0_gamma` | 30.5977 | 0.0206 |
| `BeHe_2plus_PBE0_gamma_half_displacement` | 30.5893 | 0.0123 |
| `BeHe_2plus_PBE0_kpoints` | 30.5973 | 0.0206 |
| `BeHe_2plus_PBE_gamma` | 0.0206 | 0.0206 |
| `BeHe_2plus_PBE_gamma_half_displacement` | 0.0123 | 0.0123 |
| `BeHe_2plus_PBE_kpoints` | 0.0206 | 0.0206 |
| `H2O_neutral_HF_gamma` | 0.0055 | 0.0055 |
| `H2O_neutral_HF_kpoints` | 0.0055 | 0.0055 |
| `H2O_neutral_PBE0_gamma` | 0.0056 | 0.0056 |
| `H2O_neutral_PBE0_kpoints` | 0.0056 | 0.0056 |
| `H2O_neutral_PBE_gamma` | 0.0056 | 0.0056 |
| `H2O_neutral_PBE_kpoints` | 0.0056 | 0.0056 |
| `H2_Kim_Gordon_PBE0_GPW` | 0.3116 | 0.0073 |
| `H2_Kim_Gordon_PBE_GPW` | 0.0031 | 0.0031 |
| `H2_low_spin_ROKS_PBE0_GPW` | 2754.8667 | stops: ROKS virial with HFX not available. |
| `H2_low_spin_ROKS_PBE_GPW` | stops: CPASSERT failed | stops: CPASSERT failed |
| `H2_two_molecules_Kim_Gordon_PBE0_GPW` | 0.1950 | 0.0042 |
| `H2_two_molecules_Kim_Gordon_PBE_GPW` | 0.0013 | 0.0013 |
| `H3_explicit_orbital_SIC_PBE0_GPW` | 905.7417 | stops: CPASSERT failed |
| `H3_explicit_orbital_SIC_PBE_GPW` | stops: CPASSERT failed | stops: CPASSERT failed |
| `H3_minus_HF_gamma` | 5.4199 | 0.0011 |
| `H3_minus_HF_kpoints` | 5.4203 | 0.0009 |
| `H3_minus_PBE0_gamma` | 5.4160 | 0.0009 |
| `H3_minus_PBE0_gamma_GPW` | 0.0005 | 0.0005 |
| `H3_minus_PBE0_kpoints` | 5.4161 | 0.0008 |
| `H3_minus_PBE_gamma` | 0.0008 | 0.0008 |
| `H3_minus_PBE_kpoints` | 0.0008 | 0.0008 |
| `H3_plus_HF_gamma` | 5.4715 | 0.0019 |
| `H3_plus_HF_kpoints` | 5.4715 | 0.0018 |
| `H3_plus_PBE0_gamma` | 5.4672 | 0.0019 |
| `H3_plus_PBE0_gamma_GPW` | 0.0005 | 0.0005 |
| `H3_plus_PBE0_kpoints` | 5.4672 | 0.0019 |
| `H3_plus_PBE_gamma` | 0.0019 | 0.0019 |
| `H3_plus_PBE_kpoints` | 0.0019 | 0.0019 |
| `LiH_minus_doublet_HF_gamma` | 57.6678 | 0.0015 |
| `LiH_minus_doublet_HF_kpoints` | 57.6686 | 0.0004 |
| `LiH_minus_doublet_PBE0_gamma` | 57.6816 | 0.0004 |
| `LiH_minus_doublet_PBE0_kpoints` | 57.6820 | 0.0003 |
| `LiH_minus_doublet_PBE0_kpoints_four_centre` | 57.6814 | 0.0004 |
| `LiH_minus_doublet_PBE_gamma` | 0.0003 | 0.0003 |
| `LiH_minus_doublet_PBE_kpoints` | 0.0003 | 0.0003 |
| `LiH_neutral_HF_gamma` | 0.0018 | 0.0018 |
| `LiH_neutral_HF_kpoints` | 0.0017 | 0.0017 |
| `LiH_neutral_PBE0_gamma` | 0.0015 | 0.0015 |
| `LiH_neutral_PBE0_gamma_admm` | 0.0015 | 0.0015 |
| `LiH_neutral_PBE0_kpoints` | 0.0015 | 0.0015 |
| `LiH_neutral_PBE0_kpoints_four_centre` | 0.0015 | 0.0015 |
| `LiH_neutral_PBE_gamma` | 0.0014 | 0.0014 |
| `LiH_neutral_PBE_kpoints` | 0.0014 | 0.0014 |
| `LiHeH_plus_doublet_HF_gamma` | 54.2960 | 0.0020 |
| `LiHeH_plus_doublet_HF_kpoints` | 54.2957 | 0.0020 |
| `LiHeH_plus_doublet_PBE0_gamma` | 54.3208 | 0.0020 |
| `LiHeH_plus_doublet_PBE0_kpoints` | 54.3207 | 0.0021 |
| `LiHeH_plus_doublet_PBE_gamma` | 0.0021 | 0.0021 |
| `LiHeH_plus_doublet_PBE_kpoints` | 0.0021 | 0.0021 |
| `LiHe_neutral_doublet_HF_gamma` | 0.0049 | 0.0048 |
| `LiHe_neutral_doublet_HF_kpoints` | 0.0048 | 0.0046 |
| `LiHe_neutral_doublet_PBE0_gamma` | 0.0042 | 0.0042 |
| `LiHe_neutral_doublet_PBE0_kpoints` | 0.0041 | 0.0041 |
| `LiHe_neutral_doublet_PBE_gamma` | 0.0037 | 0.0037 |
| `LiHe_neutral_doublet_PBE_kpoints` | 0.0036 | 0.0036 |
| `LiHe_plus_HF_gamma` | 34.6832 | 0.0104 |
| `LiHe_plus_HF_kpoints` | 34.6824 | 0.0104 |
| `LiHe_plus_PBE0_gamma` | 34.7344 | 0.0103 |
| `LiHe_plus_PBE0_gamma_admm` | 34.7344 | 0.0103 |
| `LiHe_plus_PBE0_kpoints` | 34.7342 | 0.0103 |
| `LiHe_plus_PBE0_kpoints_four_centre` | 34.7344 | 0.0103 |
| `LiHe_plus_PBE_gamma` | 0.0103 | 0.0103 |
| `LiHe_plus_PBE_kpoints` | 0.0103 | 0.0103 |
| `OH_minus_HF_gamma` | 24.4719 | 0.0015 |
| `OH_minus_HF_kpoints` | 24.4749 | 0.0014 |
| `OH_minus_PBE0_gamma` | 24.4691 | 0.0014 |
| `OH_minus_PBE0_kpoints` | 24.4700 | 0.0014 |
| `OH_minus_PBE_gamma` | 0.0014 | 0.0014 |
| `OH_minus_PBE_kpoints` | 0.0014 | 0.0014 |

### Molecular dynamics with atoms practically at rest: stress (1/3 trace, bar) in steps 0, 1, 2, 3

| case | the current CP2K master | this pull request |
|---|---|---|
| `H3_minus_HF_gamma_MD` | -12680.5, -12680.5, -12680.5, -12680.5 | -12619.9, -12619.9, -12619.9, -12619.9 |
| `H3_minus_HF_kpoints_MD` | -10735.3, -10735.3, -10735.3, -10735.3 | -10674.7, -10674.7, -10674.7, -10674.7 |
| `H3_minus_PBE0_gamma_MD` | -4550.2, -4550.2, -4550.2, -4550.2 | -4489.7, -4489.7, -4489.7, -4489.7 |
| `H3_minus_PBE0_kpoints_MD` | -3907.6, -3907.6, -3907.6, -3907.6 | -3847.0, -3847.0, -3847.0, -3847.0 |
| `H3_minus_PBE_gamma_MD` | -405.3, -102.5, -102.5, -163.1 | -405.3, -405.3, -405.3, -405.3 |
| `H3_minus_PBE_kpoints_MD` | -404.9, -102.1, -102.1, -162.7 | -404.9, -404.9, -404.9, -404.9 |
| `LiH_neutral_HF_gamma_MD` | -36024.3, -36024.3, -36024.3, -36024.3 | -36024.3, -36024.3, -36024.3, -36024.3 |
| `LiH_neutral_HF_kpoints_MD` | -35738.9, -35738.9, -35738.9, -35738.9 | -35738.9, -35738.9, -35738.9, -35738.9 |
| `LiH_neutral_PBE0_gamma_MD` | -34122.8, -34122.8, -34122.8, -34122.8 | -34122.8, -34122.8, -34122.8, -34122.8 |
| `LiH_neutral_PBE0_kpoints_MD` | -34006.7, -34006.7, -34006.7, -34006.7 | -34006.7, -34006.7, -34006.7, -34006.7 |
| `LiH_neutral_PBE_gamma_MD` | -32744.8, -32744.8, -32744.8, -32744.8 | -32744.8, -32744.8, -32744.8, -32744.8 |
| `LiH_neutral_PBE_kpoints_MD` | -32743.2, -32743.2, -32743.2, -32743.2 | -32743.2, -32743.2, -32743.2, -32743.2 |
| `LiHe_plus_HF_gamma_MD` | -18072.4, -18072.4, -18072.4, -18072.4 | -17684.5, -17684.5, -17684.5, -17684.5 |
| `LiHe_plus_HF_kpoints_MD` | -18217.1, -18217.1, -18217.1, -18217.1 | -17829.2, -17829.2, -17829.2, -17829.2 |
| `LiHe_plus_PBE0_gamma_MD` | -18832.0, -18832.0, -18832.0, -18832.0 | -18443.5, -18443.5, -18443.5, -18443.5 |
| `LiHe_plus_PBE0_kpoints_MD` | -18869.7, -18869.7, -18869.7, -18869.7 | -18481.2, -18481.2, -18481.2, -18481.2 |
| `LiHe_plus_PBE_gamma_MD` | -18689.6, -18300.8, -18300.8, -18300.8 | -18689.6, -18689.6, -18689.6, -18689.6 |
| `LiHe_plus_PBE_kpoints_MD` | -18690.9, -18302.1, -18302.1, -18302.1 | -18690.9, -18690.9, -18690.9, -18690.9 |

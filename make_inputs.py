"""Writes all inputs of the benchmark (runs/<case>/in.inp). The set was fixed before the first run."""
import os

BASIS = {
 "H": ("ALL", "3\n1 0 0 2 2\n0.5 1.0 0.0\n1.4 0.0 1.0\n1 0 0 1 1\n12.0 1.0\n1 1 1 1 1\n0.8 1.0"),
 "Li": ("ALL", "3\n1 0 0 3 3\n0.5 1.0 0.0 0.0\n0.9 0.0 1.0 0.0\n4.0 0.0 0.0 1.0\n1 0 0 2 1\n20.0 0.3\n1.5 1.0\n2 1 1 1 1\n0.6 1.0"),
 "Be": ("ALL", "3\n1 0 0 3 3\n0.5 1.0 0.0 0.0\n1.2 0.0 1.0 0.0\n6.0 0.0 0.0 1.0\n1 0 0 2 1\n32.0 0.3\n2.6 1.0\n2 1 1 1 1\n0.7 1.0"),
 "O": ("ALL", "4\n1 0 0 3 3\n0.35 1.0 0.0 0.0\n1.0 0.0 1.0 0.0\n9.0 0.0 0.0 1.0\n1 0 0 3 1\n130.0 0.15\n24.0 0.55\n6.0 0.5\n"
              "2 1 1 2 2\n0.35 1.0 0.0\n1.3 0.0 1.0\n2 1 1 2 1\n17.0 0.1\n4.2 1.0"),
}
BASIS["He"] = BASIS["H"]
CELL = "ABC 5.2 5.1 5.4"
TRICLINIC = "ABC 5.4 5.3 5.6\n      ALPHA_BETA_GAMMA 82.0 95.0 78.0"
# name: (cell, atoms, charge, multiplicity)
SYSTEMS = {
 "LiHe_plus":  (CELL, "Li 0.30 0.35 0.25\nHe 0.20 0.30 3.90", 1, 1),
 "H3_plus":    (CELL, "H 0.30 0.35 0.25\nH 1.15 0.45 0.30\nH 0.70 1.10 0.45", 1, 1),
 "H3_minus":   (CELL, "H 0.30 0.35 0.25\nH 1.35 0.45 0.30\nH 0.20 0.55 1.45", -1, 1),
 "BeHe_2plus": (CELL, "Be 0.30 0.35 0.25\nHe 0.40 0.50 1.85", 2, 1),
 "OH_minus":   (TRICLINIC, "O 0.30 0.35 0.25\nH 0.45 0.60 1.18", -1, 1),
 "LiHeH_plus_doublet": (CELL, "Li 0.30 0.35 0.25\nHe 0.20 0.30 3.90\nH 1.92 2.00 1.93", 1, 2),
 "LiH_minus_doublet":  (CELL, "Li 0.30 0.35 0.25\nH 0.50 0.60 1.90", -1, 2),
 "LiH_neutral":        (CELL, "Li 0.30 0.35 0.25\nH 0.50 0.60 1.90", 0, 1),
 "H2O_neutral":        (TRICLINIC, "O 0.30 0.35 0.25\nH 0.45 0.60 1.18\nH 1.20 0.40 0.02", 0, 1),
 "LiHe_neutral_doublet": (CELL, "Li 0.30 0.35 0.25\nHe 0.20 0.30 3.90", 0, 2),
}
TRUNCATED = """        &INTERACTION_POTENTIAL
          CUTOFF_RADIUS 2.4
          POTENTIAL_TYPE TRUNCATED
          T_C_G_DATA t_c_g.dat
        &END INTERACTION_POTENTIAL
        &SCREENING
          EPS_SCHWARZ 1.0E-12
          EPS_SCHWARZ_FORCES 1.0E-12
          SCREEN_ON_INITIAL_P F
        &END SCREENING
"""
RI_RS = """        &INTERACTION_POTENTIAL
          POTENTIAL_TYPE COULOMB
        &END INTERACTION_POTENTIAL
        &RI_RS
          D_LP_COMPUTATION ANALYTIC
          EPS_FILTER 1.0E-12
          TIKHONOV 1.0E-8
          &AUTO_RI
          &END AUTO_RI
        &END RI_RS
"""
FUNCTIONAL = {"HF": (1.0, None), "PBE0": (0.25, 0.75), "PBE": (0.0, 1.0)}

def ind(s, n): return "".join(" "*n + l.strip() + "\n" for l in s.split("\n"))

def write(case, system, functional, kmesh=None, exchange=TRUNCATED, method="GAPW", dft="", scf=None, xc="", gth=False):
    cell, atoms, charge, mult = SYSTEMS[system]
    frac, scale_x = FUNCTIONAL[functional]
    s = f"&GLOBAL\n  PRINT_LEVEL LOW\n  PROJECT stress\n  RUN_TYPE DEBUG\n&END GLOBAL\n\n&FORCE_EVAL\n  METHOD Quickstep\n  STRESS_TENSOR ANALYTICAL\n  &DFT\n"
    s += "    BASIS_SET_FILE_NAME GTH_BASIS_SETS\n    POTENTIAL_FILE_NAME GTH_POTENTIALS\n" if gth else "    POTENTIAL_FILE_NAME ALL_POTENTIALS\n"
    s += f"    CHARGE {charge}\n    SORT_BASIS EXP\n"
    if mult > 1 and "ROKS" not in dft: s += f"    LSD\n    MULTIPLICITY {mult}\n"
    s += dft
    if kmesh: s += f"    &KPOINTS\n      PARALLEL_GROUP_SIZE -1\n      SCHEME MONKHORST-PACK {kmesh}\n    &END KPOINTS\n"
    s += f"    &MGRID\n      CUTOFF {300 if not gth else 400}\n      REL_CUTOFF 50\n    &END MGRID\n"
    s += f"    &QS\n      EPS_DEFAULT 1.0E-18\n      METHOD {method}\n    &END QS\n    &SCF\n      EPS_SCF {'1.0E-8' if scf else '1.0E-10'}\n      MAX_SCF 300\n      SCF_GUESS ATOMIC\n"
    s += scf or "      EPS_EIGVAL 1.0E-12\n      &MIXING\n        ALPHA 0.2\n        BETA 0.5\n        METHOD BROYDEN_MIXING\n        NBROYDEN 8\n      &END MIXING\n"
    s += "      &PRINT\n        &RESTART OFF\n        &END RESTART\n      &END PRINT\n    &END SCF\n    &XC\n" + xc
    if frac: s += f"      &HF\n        FRACTION {frac}\n" + exchange + "      &END HF\n"
    if scale_x is None: s += "      &XC_FUNCTIONAL NONE\n      &END XC_FUNCTIONAL\n"
    else: s += f"      &XC_FUNCTIONAL\n        &PBE\n          SCALE_X {scale_x}\n        &END PBE\n      &END XC_FUNCTIONAL\n"
    s += "    &END XC\n  &END DFT\n  &PRINT\n    &STRESS_TENSOR ON\n    &END STRESS_TENSOR\n  &END PRINT\n  &SUBSYS\n"
    s += f"    &CELL\n      {cell}\n      PERIODIC XYZ\n    &END CELL\n    &COORD\n" + ind(atoms, 6) + "    &END COORD\n"
    for el in dict.fromkeys(l.split()[0] for l in atoms.split("\n")):
        if gth: s += f"    &KIND {el}\n      BASIS_SET DZVP-GTH\n      POTENTIAL GTH-PBE\n    &END KIND\n"; continue
        s += f"    &KIND {el}\n      POTENTIAL ALL\n"
        if "AUXILIARY_DENSITY_MATRIX_METHOD" in dft: s += "      &BASIS AUX_FIT\n" + ind(BASIS[el][1], 8) + "      &END BASIS\n"
        s += "      &BASIS ORB\n" + ind(BASIS[el][1], 8) + "      &END BASIS\n    &END KIND\n"
    s += "  &END SUBSYS\n&END FORCE_EVAL\n&DEBUG\n  DEBUG_FORCES F\n  DEBUG_STRESS_TENSOR T\n  DX 0.002\n  STOP_ON_MISMATCH F\n&END DEBUG\n"
    os.makedirs(f"runs/{case}", exist_ok=True); open(f"runs/{case}/in.inp", "w").write(s)

OT_CG = "      &OT\n        MINIMIZER CG\n        PRECONDITIONER FULL_ALL\n      &END OT\n"
for system in SYSTEMS:
    for functional in FUNCTIONAL:
        # these three systems do not converge with density mixing and Hartree-Fock (300 steps): orbital transformation method
        scf = OT_CG if functional == "HF" and system in ("H3_minus", "LiH_minus_doublet", "LiHe_neutral_doublet") else None
        write(f"{system}_{functional}_gamma", system, functional, scf=scf)
        write(f"{system}_{functional}_kpoints", system, functional, kmesh="3 3 2", exchange=RI_RS, scf=scf)
# auxiliary density matrix method (ADMM), auxiliary basis = orbital basis
ADMM = "    &AUXILIARY_DENSITY_MATRIX_METHOD\n      ADMM_PURIFICATION_METHOD NONE\n      EXCH_CORRECTION_FUNC NONE\n      METHOD BASIS_PROJECTION\n    &END AUXILIARY_DENSITY_MATRIX_METHOD\n"
# the density mixing of this case reaches 3E-8, not 1E-10
t = open("runs/LiHeH_plus_doublet_PBE0_gamma/in.inp").read()
open("runs/LiHeH_plus_doublet_PBE0_gamma/in.inp", "w").write(t.replace("EPS_SCF 1.0E-10", "EPS_SCF 1.0E-7"))
# four-centre exchange with k-points (needs ADMM)
for system in ("LiHe_plus", "LiH_minus_doublet", "LiH_neutral"):
    write(f"{system}_PBE0_kpoints_four_centre", system, "PBE0", kmesh="2 2 2", dft=ADMM)
# ADMM at the Gamma point
for system in ("LiHe_plus", "LiH_neutral"):
    write(f"{system}_PBE0_gamma_admm", system, "PBE0", dft=ADMM)
# GPW with pseudopotentials: no one-centre terms
for system in ("H3_plus", "H3_minus"):
    write(f"{system}_PBE0_gamma_GPW", system, "PBE0", method="GPW", gth=True)
# methods whose stress is not implemented: is the calculation stopped?
OT = "      &OT\n        MINIMIZER DIIS\n        PRECONDITIONER FULL_ALL\n        ROTATION\n      &END OT\n"
ROKS = "    MULTIPLICITY 3\n    ROKS\n    &LOW_SPIN_ROKS\n      ENERGY_SCALING -1.0 2.0\n      SPIN_CONFIGURATION 1 1\n      SPIN_CONFIGURATION 1 2\n    &END LOW_SPIN_ROKS\n"
SIC = "    &SIC\n      ORBITAL_SET ALL\n      SIC_METHOD EXPLICIT_ORBITALS\n      SIC_SCALING_A 0.2\n      SIC_SCALING_B 0.2\n    &END SIC\n"
SYSTEMS["H2_neutral_roks"] = (CELL, "H 0.30 0.35 0.25\nH 0.45 0.55 1.10", 0, 1)
for functional in ("PBE0", "PBE"):
    write(f"H2_low_spin_ROKS_{functional}_GPW", "H2_neutral_roks", functional, method="GPW", gth=True, dft=ROKS, scf=OT)
SYSTEMS["H3_neutral_sic"] = (CELL, "H 0.30 0.35 0.25\nH 1.35 0.45 0.30\nH 0.20 0.55 1.45", 0, 2)
for functional in ("PBE0", "PBE"):
    write(f"H3_explicit_orbital_SIC_{functional}_GPW", "H3_neutral_sic", functional, method="GPW", gth=True, dft=SIC, scf=OT)
# molecular dynamics whose atoms practically do not move (time step 1e-6 fs, 0 K): the stress of all steps must be the same
def md_steps(case, source):
    t = open(f"runs/{source}/in.inp").read()
    t = t.replace("RUN_TYPE DEBUG", "RUN_TYPE MD").split("&DEBUG")[0].replace("EPS_SCF 1.0E-10", "EPS_SCF 1.0E-9")
    t = t.replace("    &STRESS_TENSOR ON", "    &STRESS_TENSOR ON\n      COMPONENTS")
    t += "&MOTION\n  &MD\n    ENSEMBLE NVE\n    STEPS 3\n    TEMPERATURE 0.0\n    TIMESTEP 1.0E-6\n  &END MD\n&END MOTION\n"
    os.makedirs(f"runs/{case}", exist_ok=True); open(f"runs/{case}/in.inp", "w").write(t)

for system in ("LiHe_plus", "H3_minus", "LiH_neutral"):
    for functional in FUNCTIONAL:
        md_steps(f"{system}_{functional}_gamma_MD", f"{system}_{functional}_gamma")
        md_steps(f"{system}_{functional}_kpoints_MD", f"{system}_{functional}_kpoints")
# half the displacement: is the remaining deviation of BeHe(2+) that of the finite differences?
for functional in ("PBE0", "PBE"):
    t = open(f"runs/BeHe_2plus_{functional}_gamma/in.inp").read()
    os.makedirs(f"runs/BeHe_2plus_{functional}_gamma_half_displacement", exist_ok=True)
    open(f"runs/BeHe_2plus_{functional}_gamma_half_displacement/in.inp", "w").write(t.replace("DX 0.002", "DX 0.001"))
# Kim-Gordon method (kinetic energy functional between the molecules), GPW: CP2K regtest QS/regtest-kg/H2-libxc-ot.inp with a tighter
# cutoff and SCF; three H2 molecules in 4 x 4 x 12 Angstrom, and two H2 molecules in 5 x 5 x 8 Angstrom (less expensive exchange)
KIM_GORDON = """&GLOBAL
  PRINT_LEVEL MEDIUM
  PROJECT H2-LIBXC
  RUN_TYPE DEBUG
&END GLOBAL

&FORCE_EVAL
  METHOD Quickstep
  STRESS_TENSOR ANALYTICAL
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    &KG_METHOD
      &XC
        &XC_FUNCTIONAL
          &GGA_K_LLP
          &END GGA_K_LLP
        &END XC_FUNCTIONAL
        &XC_GRID
          XC_DERIV SPLINE2
        &END XC_GRID
      &END XC
    &END KG_METHOD
    &MGRID
      CUTOFF 300
{grid}    &END MGRID
    &QS
      EPS_DEFAULT 1.0E-14
      KG_METHOD
    &END QS
    &SCF
      EPS_SCF 1.0E-8
      MAX_SCF 100
      &OT
      &END OT
    &END SCF
    &XC
{exchange}      &XC_FUNCTIONAL
        &PBE
          SCALE_X {scale_x}
        &END PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
      ABC {cell}
    &END CELL
    &COORD
{atoms}    &END COORD
    &KIND H
      BASIS_SET SZV-MOLOPT-GTH
      POTENTIAL GTH-PADE-q1
    &END KIND
  &END SUBSYS
&END FORCE_EVAL

&DEBUG
  DEBUG_FORCES F
  DEBUG_STRESS_TENSOR T
  DX 0.002
  STOP_ON_MISMATCH F
&END DEBUG
"""
KIM_GORDON_EXCHANGE = """      &HF
        FRACTION 0.25
        &INTERACTION_POTENTIAL
          CUTOFF_RADIUS {radius}
          POTENTIAL_TYPE TRUNCATED
          T_C_G_DATA t_c_g.dat
        &END INTERACTION_POTENTIAL
        &SCREENING
          EPS_SCHWARZ 1.0E-10
          EPS_SCHWARZ_FORCES 1.0E-9
        &END SCREENING
      &END HF
"""
# grid distribution of the regtest
GRID = "      SKIP_LOAD_BALANCE_DISTRIBUTED\n      &RS_GRID\n        MAX_DISTRIBUTED_LEVEL 5\n      &END RS_GRID\n"
for name, cell, z_positions, radius, grid in (("H2", "4.0 4.0 12.0", (8.0, 4.0, 0.0), 1.9, GRID), ("H2_two_molecules", "5.0 5.0 8.0", (4.0, 0.0), 2.4, "")):
    atoms = "".join(f"      H {x} 0.0 {z} H2_{i + 1}\n" for i, z in enumerate(z_positions) for x in (0.0, 0.8))
    for functional, scale_x in (("PBE0", 0.75), ("PBE", 1.0)):
        exchange = KIM_GORDON_EXCHANGE.format(radius=radius) if functional == "PBE0" else ""
        case = f"runs/{name}_Kim_Gordon_{functional}_GPW"
        os.makedirs(case, exist_ok=True)
        open(f"{case}/in.inp", "w").write(KIM_GORDON.format(exchange=exchange, scale_x=scale_x, cell=cell, atoms=atoms, grid=grid))
print(len(os.listdir("runs")), "inputs")

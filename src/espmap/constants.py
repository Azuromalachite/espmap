"""Physical constants, measurement contract versions, and schema identifiers."""


CLI_DESCRIPTION = """
esp_map.py — electrostatic-potential maps for organic molecules,
                with a colormap that is not a dataviz disaster.

    pip install pyscf rdkit scikit-image matplotlib cmcrameri colorspacious
    python esp_map.py --selftest
    python esp_map.py --file drawn.cdxml --check          # is the drawing unambiguous?
    python esp_map.py --smiles "Clc1ccccc1" --lim 25 --out esp.png
    python esp_map.py --file drawn.cdxml --lim 25 --out esp.png
    python esp_map.py --molecule bromobenzene --cmap vik --lim 25 --out esp.png

FIXED IN v4 (adversarial review 2, see esp-adversarial-review-2.md)
    --spin built a RESTRICTED solver: RKS on O with spin=2 returned a
      converged, meaningless -74.998688 Ha against UKS -75.000759. Now UKS
      when spin != 0, with <S^2> reported, so radicals are actually computable.
    sigma-hole axis was hard-coded to a benzene ring (atoms 0..5). Axis errors
      of 25-40 deg on other halides; CC(=O)OCCCl reported -0.05 where the
      correct axis gives +1.84. Now taken from the substituent's own bond.
    .xyz carried no connectivity, so EVERY xyz file was rejected as a salt.
      Bonds are now perceived and sanitised.
    One file reader and one conformer embedder, where there were two of each:
      the xyz repair had landed in the gate's copy and not the geometry path.
    --lim on a SEQUENTIAL scale re-imposed (-lim, +lim) -- the exact symmetric
      range that branch exists to avoid. --vmin/--vmax added instead.
    The gate parsed one object while the SCF computed another; the approved
      structure is now asserted against the computed one. (Review 3, H2: that
      assertion compared the input with itself. verify_computed now checks
      the coordinates PySCF receives.)
    Fluorine no longer reports a sigma-hole, because it does not form one.

NEW IN v3 — the structure check (--check)

    A drawing can be perfectly legible to a chemist and still be ambiguous to
    a machine, and the pipeline will happily compute a flawless ESP map of a
    molecule you did not mean. Every structure is therefore gated BEFORE any
    geometry or SCF work:

      REJECTED  valence/charge errors, R-groups and query atoms, radicals
                without --spin (open shells need UKS), and disconnected fragments -- a
                salt has no single ESP surface and the counter-ion dominates
                it (sodium acetate forced through reaches +113 kcal/mol,
                against +61 for acetic acid's own proton).
      WARNED    undrawn E/Z geometry; two or more stereocentres with no
                wedges; elements outside the tested set.
      NOTED     one unspecified stereocentre (the two enantiomers have
                mirror-image ESP -- identical values, reflected picture),
                reachable tautomers, net charge, isotopes.
      --require-stereo makes every stereo element the input leaves open a
                REJECTION: centres, E/Z, 'either' marks, stereogenic
                cumulenes, hindered biaryl axes and helicenes. 3D
                coordinates fix every element.

    The stereochemistry wording is measured, not assumed: threonine's two
    diastereomers differ in mean ESP extrema by 1.6 (V_min) and 1.9 (V_max)
    kcal/mol at def2-SVP, against a spread of up to 1.25 between MMFF seeds
    of one diastereomer (bench/error_budget.jsonl; the earlier "0.9 against
    0.4" had no data behind it and did not reproduce, review 3 H8).
    Stereochemistry moves the numbers about as much as conformer choice does,
    and the SHAPE of the surface more.

NEW IN v3 — structure input from a drawing program

    --file reads .mol .sdf .cdxml .xyz .pdb, i.e. what ChemDraft, ChemDraw,
    Ketcher or MarvinSketch export. The load-bearing distinction is 2D vs 3D:
    a drawn structure exported as MOL/SDF/CDXML is a FLAT PICTURE, every z
    zero. Feeding it to an SCF would give a planar molecule and a confidently
    wrong map, so a 2D file has its coordinates discarded, a 3D conformer
    generated, and says so loudly. A file with real 3D coordinates is used
    as-is; missing hydrogens are added and relaxed with the heavy atoms
    frozen, which reproduces the all-atom result exactly (+6.61 both ways).

NEW IN v3 — SMILES input
    --smiles builds 3D coordinates with RDKit ETKDGv3 + MMFF94s. Measured
    against two reference geometries for the chlorobenzene sigma-hole:

        idealised bond lengths   +9.83 kcal/mol   (C-Cl 1.7400 A)
        SMILES + MMFF94s         +9.94            (C-Cl 1.7209 A)
        B3LYP/def2-SVP optimised +9.54

    a 0.40 kcal/mol spread, an order of magnitude below the basis-set error
    (bench/error_budget.jsonl, def2-TZVP). A force-field geometry is adequate
    for this quantity on this molecule. It is NOT for small anions: MMFF
    puts nitrite's N-O at 1.42 A against 1.25 and moves V_min/V_max by up to
    6.5 kcal/mol (bench/anion_geometry.jsonl). Use --optimize there.

    ETKDG is stochastic, so --seed is fixed by default: without it the same
    SMILES gives a different conformer every run. Conformer effect on the ESP
    extrema, lowest- vs highest-energy MMFF conformer (review 2; prose, with
    no bench/ row, unlike the C18 figures below):

        paracetamol (2 rotatable bonds)  V_max +61.13 -> +62.33
        glycerol    (4 rotatable bonds)  V_max +60.33 -> +61.26

    about 1 kcal/mol for these small molecules, and ~1.1 across 8 EXTENDED
    conformers of a C18 acetate. That does not survive folding: the two
    compact C18 conformers widened V_min to 5.2 and V_max to 2.5 kcal/mol
    and changed the negative surface area by 60 % (bench/conformers.jsonl,
    bench/f9_recheck.jsonl). Extrema are robust only while the molecule does
    not fold onto itself; the SHAPE of the surface is never robust.

    CHARGED SPECIES CHANGE THE COLORMAP PROBLEM. Benzoate's surface runs
    -158.7 to -40.7 kcal/mol -- no sign change anywhere. A diverging map
    centred on zero puts that entire molecule at one end of the ramp and
    hides 118 kcal/mol of real structure. v3 detects this and switches to a
    sequential scale over the actual range. The "symmetric about zero, always"
    rule in esp-colormaps.md is correct for NEUTRAL molecules only.

CHANGES IN v2 (all driven by the adversarial review, see esp-adversarial-review.md)
    F1  default basis raised def2-SVP -> def2-TZVP. At double zeta the
        chlorobenzene sigma-hole is wrong by +3.5 kcal/mol, which was enough
        to invert a published claim. --basis is still free, but a
        double-zeta basis now prints a warning naming the measured error.
    F3  the "density integral ~= nelec" check is NOT a validation of this
        pipeline and no longer pretends to be: it varies -5%..+7% with grid
        spacing while V_max moves 0.5%. Reported as a diagnostic, never gating.
    F4  the isosurface is now checked to be CLOSED (Euler characteristic 2)
        and strictly interior to the grid box. A clipped surface silently
        changed V_max by 26% in the review. Hard failure by default.
    F5  int1e_grids chunk is sized from nao to a memory budget; the old fixed
        chunk asked for 9.7 GB at 900 basis functions.
    F6  --lim no longer silently auto-scales, which is the one thing the
        accompanying document tells you never to do.
    F7  --selftest exercises the ESP sign and magnitude against known values.
        The v1 sign error was found by hand; now it is an assertion.
    F8  per-vertex normal orientation replaces a global flip whose test
        statistic was numerical noise.

WHAT IT DOES
    1. DFT single point (PySCF)
    2. electron density on a regular grid
    3. marching cubes at rho = 0.002 e/bohr^3 (Bader et al. 1987; encloses
       98.5-99.1 % of the electrons here, bench/isosurface_enclosed.jsonl)
    4. ESP evaluated ONLY at the isosurface vertices, not on a full grid
       -- ~10^4 points instead of ~10^6, so this costs seconds, and the
          potential is evaluated exactly where it is displayed rather than
          interpolated onto the surface from a cube file. An established
          approach (Bulat et al. 2010; Lu & Chen 2012), see docs/prior-art.md
    5. z-buffered render with deliberately weak shading, so the colormap's
       lightness carries the data instead of fighting the lighting

COLOR CONVENTION
    Every colormap is oriented warm/red = NEGATIVE V = electron-rich, the
    entrenched chemistry reading. Fixing perception should not silently flip
    the sign convention too.

WHAT THIS IS AND IS NOT
    An instrument for making legible pictures and for order-of-magnitude
    reasoning. Quantitative V_max values carry, at minimum, a basis-set
    uncertainty; gas phase unless --solvent is given; geometries are idealised unless you
    supply your own. Do not quote a number from it against a margin smaller
    than the convergence tests reported in the review.
"""


# Kept in sync with root esp_map.__version__ (verified at import and in tests).
__version__ = "0.3.2"


BOHR = 0.52917721092


HA2KCAL = 627.5095


AU2DEBYE = 2.541746473


# esp_at_points sums the solute's nuclei and (PCM-polarised) electrons only;
# the potential of the PCM surface charges is not added (review 3 H7).
SOLVENT_ESP = {False: "polarised solute only (reaction field excluded)",
               True: "polarised solute + PCM reaction field"}


ISO_BADER = 0.002


# basis sets at or below double zeta; penalty measured in the review
def basis_key(name):
    """One spelling per basis set. PySCF resolves def2-TZVP, def2tzvp and
    DEF2_TZVP to the same basis; review 4 N9 found them giving three
    analysis_keys, and --basis def2svp skipping the double-zeta warning.
    Review 5 R13: Pople polarisation is spelled two ways, 6-31G(d) = 6-31G*
    and 6-31G(d,p) = 6-31G** (same nao), so those are folded too."""
    k = "".join(c for c in name.lower() if c not in "-_ ")
    return k.replace("(d,p)", "**").replace("(d)", "*")


# Review 5 R13: the list stopped at six names, so cc-pVDZ, 6-31G** or
# pcseg-1 ran without the double-zeta warning or the basis budget row.
# tests/test_fast.py checks every name here resolves in PySCF (def2-SV(P),
# listed before, does not, so no run could carry it).
SMALL_BASIS_NAMES = ("sto-3g", "3-21g", "6-31g", "6-31g*", "6-31g**", "6-31+g*",
                     "6-31+g**", "6-31++g**", "def2-svp", "def2-svpd", "cc-pvdz",
                     "aug-cc-pvdz", "pcseg-1", "aug-pcseg-1")


SMALL_BASIS = {basis_key(b) for b in SMALL_BASIS_NAMES}


def basis_is_small(name):
    """Double-zeta or smaller: the bases the +3.5 kcal/mol basis row and the
    warning describe. Review 6 S23: a list of names missed STO-6G, pcseg-0,
    6-31++G, 6-31G(2d) and 6-31G(2df,p), which ran with no warning and no
    budget row. So, beside the list, by family: STO-nG and 3-21G (minimal
    and split-valence), Pople 6-31G with any polarisation or diffuse marks
    (6-311G is triple-zeta), the Karlsruhe SV family, Dunning and Jensen
    double-zeta (cc-pVDZ, pcseg-0/1) and anything spelled DZ/DZP."""
    import re
    k = basis_key(name)
    if k in SMALL_BASIS:
        return True
    k = k.replace("aug", "")
    return bool(re.match(r"sto\d+g", k) or k.startswith("321g")
                or (k.startswith("631") and not k.startswith("6311"))
                or "svp" in k or k.startswith("sv") or "vdz" in k
                or re.fullmatch(r"pcseg[01]", k) or re.search(r"(^|[^t])dzp?$", k))


# dielectric constants for --solvent. Measured effect on the chlorobenzene
# sigma-hole: gas +9.83 -> chloroform +7.14 -> water +6.22 kcal/mol, i.e. the
# solvent axis is CO-DOMINANT with the basis-set axis (+3.54). Do not quote a
# condensed-phase number from a gas-phase run. That is the polarised-solute
# convention; with the reaction field added the shifts are +0.05 (water) and
# -0.34 (chloroform), bench/solvent_convention.jsonl (review 3 H7).
SOLVENTS = {"vacuum": None, "water": 78.3553, "dmso": 46.826, "methanol": 32.613,
            "acetonitrile": 35.688, "chloroform": 4.7113, "toluene": 2.3741,
            "hexane": 1.8819}


# nao above which an SCF stops being an interactive operation (measured:
# 253 nao -> 165 s, 298 -> 224 s on one core)
NAO_WARN, NAO_REFUSE = 450, 1200


BLOCK, WARN, INFO = "BLOCK", "WARN", "INFO"


MOLECULES = {"bromobenzene": ("Br", 1.890), "chlorobenzene": ("Cl", 1.740),
             "iodobenzene": ("I", 2.095), "fluorobenzene": ("F", 1.354),
             "benzene": ("H", 1.080)}


GEOMETRY_SHA1_COVERS = ("symbols and xyz_angstrom at %.8f, one 'Sym x y z' line "
                        "per atom, newline-joined; not charge or spin")


# Review 7 R7-7: an equal analysis_key says two records were computed under
# one protocol, not by one program. Two espmap builds may compute the same
# protocol differently (the box margin did, before review 7 put it in the
# key), and a version warning was the only guard. A measurement contract
# names the numerical behaviour a build has: the SCF, grid lattice,
# isosurface, ESP evaluation and site partition that turn an analysis_key
# into numbers. Two records from different builds compare only under one
# known contract.
#
# The contract lives here, not in the record: espmap.record/1 is frozen (the
# user's decision on the v0.3.1 branch). A release's contract is looked up
# by the espmap_version every record already carries; a dev build has none,
# and compares only with records from its own commit.
#
# Bump MEASUREMENT_CONTRACT (espmap.numeric/2, ...) in any change that moves
# a number under an unchanged analysis_key, and add the new contract to
# MEASUREMENT_CONTRACTS. At every release, add its version to
# CONTRACT_BY_RELEASE under MEASUREMENT_CONTRACT (tests/test_fixtures.py
# fails a release version that is missing, and pins the fixture numbers to
# the contract they were computed under).
MEASUREMENT_CONTRACT = "espmap.numeric/1"


MEASUREMENT_CONTRACTS = {
    "espmap.numeric/1": "the numerics of espmap v0.3.0: analysis_key with margin_bohr, "
                        "lattice origin at min(coords) - margin, marching cubes at the "
                        "isovalue, ESP on the isosurface vertices, both partition rules",
}


# Every release and the contract its numbers keep. v0.2.x declares none:
# its records do not compare with any other build's.
CONTRACT_BY_RELEASE = {"0.3.0": "espmap.numeric/1", "0.3.1": "espmap.numeric/1", "0.3.2": "espmap.numeric/1"}


# per-site-spec P2 (docs/per-site-spec.md). Atom maps and caller-defined
# reaction sites arrive with P1; here sites are the default groups (each heavy
# atom with its hydrogens) and atoms carry whatever map the input had.
SITES_SCHEMA = "espmap.sites/1"


# The whole --json record (review 4 N5). Its key tree is docs/record-schema.json,
# checked in both directions by the slow suite; outside analysis_key, like
# SITES_SCHEMA, so a schema bump never makes two calculations incomparable.
RECORD_SCHEMA = "espmap.record/1"


PARTITION_RULES = ("nearest_nucleus", "radius_scaled")


# Bondi van der Waals radii (A), with Mantina et al. 2009 for B, which Bondi
# does not list. Every TESTED_ELEMENTS entry has one; an element outside gets
# no radius-scaled partition rather than a guessed radius.
BONDI = {"H": 1.20, "B": 1.92, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47,
         "Si": 2.10, "P": 1.80, "S": 1.80, "Cl": 1.75, "Br": 1.85, "I": 1.98,
         "Se": 1.90}


_POLAR = {"N", "O", "S"}


# A fraction of the surface AREA (review 5 R14 suggested 5 %); not the same
# quantity as SIGN_CHANGE_MIN, which is a ratio of potential values.
GIPF_MIN_AREA_FRACTION = 0.05


H_SOURCES = ("supplied", "generated", "generated_relaxed", "optimised")


# Measured sensitivities a record points to (spec section 5). Each value is
# recomputed from its bench/ file by tests/test_claims.py, under the same id
# the README table uses. A row is evidence about the method on the molecule
# named, not an error bar on this run's sites.
BUDGET = (
    dict(id="basis", axis="basis def2-SVP -> def2-TZVPP", statistic="shift, sigma-hole V_max",
         kcal_mol=3.54, measured_on="chlorobenzene", source="bench/error_budget.jsonl"),
    dict(id="solvent water", axis="solvent gas -> PCM water, polarised solute only",
         statistic="shift, sigma-hole V_max", kcal_mol=-3.60, measured_on="chlorobenzene",
         source="bench/solvent_convention.jsonl"),
    dict(id="solvent chloroform", axis="solvent gas -> PCM chloroform, polarised solute only",
         statistic="shift, sigma-hole V_max", kcal_mol=-2.69, measured_on="chlorobenzene",
         source="bench/solvent_convention.jsonl"),
    dict(id="functional", axis="functional B3LYP / PBE0 / M06-2X / HF",
         statistic="spread, sigma-hole V_max", kcal_mol=0.69, measured_on="chlorobenzene",
         source="bench/error_budget.jsonl"),
    dict(id="grid", axis="grid spacing 0.26 -> 0.16 bohr", statistic="shift, sigma-hole V_max",
         kcal_mol=0.04, measured_on="chlorobenzene", source="bench/error_budget.jsonl"),
    dict(id="anion geometry", axis="geometry MMFF -> DFT, PCM water",
         statistic="max |shift|, V_min and V_max", kcal_mol=6.5,
         measured_on="nitrite, thiocyanate, enolate", source="bench/anion_geometry.jsonl"),
    dict(id="partition small anions", axis="partition rule, radius_scaled - nearest_nucleus",
         statistic="max |delta|, site area-weighted mean", kcal_mol=3.0,
         measured_on="nitrite, thiocyanate, enolate", source="bench/site_partition.jsonl"),
    dict(id="partition C18", axis="partition rule, radius_scaled - nearest_nucleus",
         statistic="max |delta|, site area-weighted mean", kcal_mol=3.95,
         measured_on="Z3Z13-18:OAc, 10 conformers", source="bench/site_partition.jsonl"),
    dict(id="conformer C18", axis="conformer, extended and folded",
         statistic="median site range, site area-weighted mean", kcal_mol=5.1,
         measured_on="Z3Z13-18:OAc, 10 conformers", source="bench/site_partition.jsonl"),
    dict(id="grid mean", axis="grid spacing 0.26 -> 0.16 bohr",
         statistic="max |shift|, site area-weighted mean", kcal_mol=0.15,
         measured_on="nitrite, thiocyanate, enolate, chlorobenzene",
         source="bench/site_partition.jsonl"),
)

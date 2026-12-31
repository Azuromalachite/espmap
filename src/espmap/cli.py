"""Command-line interface and orchestration entry point."""

import argparse
import sys

import numpy as np

from espmap import electronic as _mod_electronic
from espmap import geometry as _mod_geometry
from espmap import records as _mod_records
from espmap.colormaps import (
    SIGN_CHANGE_MIN,
    build_maps,
    choose_scale,
    cmap_after_scf,
    cmap_preflight,
    sign_change_ratio,
)
from espmap.compare import compare_main
from espmap.constants import (
    BLOCK,
    BOHR,
    CLI_DESCRIPTION,
    HA2KCAL,
    ISO_BADER,
    MOLECULES,
    NAO_REFUSE,
    NAO_WARN,
    RECORD_SCHEMA,
    SOLVENTS,
    SOLVENT_ESP,
)
from espmap.electronic import (
    electronic_report,
    esp_at_points,
    gpu_untested,
    reaction_field_at_points,
    total_dm,
)
from espmap.ensembles import N_EMBED, ensemble_main
from espmap.gate import (
    check_identity,
    check_structure,
    from_file,
    input_invalid_reason,
    parse_for_check,
    print_check,
)
from espmap.geometry import conformer_note
from espmap.records import (
    analysis_fields,
    declared_geometry_method,
    dipole_about_nuclear_centre,
    gate_report,
    geometry_method,
    geometry_record,
    monosubstituted_benzene,
    optimize_would_move_supplied,
    record_key,
    render_fields,
    scale_provenance,
    surface_report,
    validity,
)
from espmap.render import esp_figure, render
from espmap.selftest import selftest
from espmap.sites import (
    area_stats,
    budget_rows,
    gipf_stats,
    load_site_groups,
    record_bonds,
    resolve_site_groups,
    sigma_hole_record,
    site_context,
    sites_block,
    tri_atom_arrays,
)
from espmap.surface import extract_surface


def main():
    if sys.argv[1:2] == ["uncertainty"]:
        from espmap.uncertainty import uncertainty_main
        raise SystemExit(uncertainty_main(sys.argv[2:]))
    if sys.argv[1:2] == ["compare"]:
        raise SystemExit(compare_main(sys.argv[2:]))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ap = argparse.ArgumentParser(
        epilog="Saved records: espmap compare --help or espmap uncertainty --help",
        description=CLI_DESCRIPTION, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--selftest", action="store_true",
                    help="validate the ESP sign and magnitude, then exit")
    ap.add_argument("--smiles", help="build 3D coordinates from SMILES (RDKit)")
    ap.add_argument("--file", help="read a structure file: .mol .sdf .cdxml .xyz "
                                   ".pdb — i.e. what a drawing program exports")
    ap.add_argument("--record", type=int, default=None,
                    help="1-based record to compute from a multi-record SDF/CDXML; "
                         "without it such a file is refused")
    ap.add_argument("--geometry-origin", default=None, metavar="LABEL",
                    help="how a --file or --atoms geometry was made, e.g. "
                         "'dft:b3lyp/def2-tzvp/water', 'mmff94s', 'etkdg_mmff94s' "
                         "or 'idealised' (any geometry_method label). It enters "
                         "analysis_key; an SDF declares it instead as an "
                         "'espmap_geometry_origin' (or 'geometry') property. "
                         "Undeclared geometries are keyed 'undeclared'")
    ap.add_argument("--seed", type=lambda s: int(s, 0), default=0xC0FFEE,
                    help="ETKDG random seed; fixed so runs are reproducible")
    ap.add_argument("--nconfs", type=int, default=20,
                    help="conformers to embed; the lowest-energy one is used")
    ap.add_argument("--optimize", action="store_true",
                    help="DFT geometry optimisation after the force field "
                         "(slow; measured worth 0.40 kcal/mol on a sigma-hole, up to 6.5 on small anions)")
    ap.add_argument("--molecule", default="bromobenzene", choices=sorted(MOLECULES))
    ap.add_argument("--atoms", help="PySCF atom string; overrides --molecule")
    ap.add_argument("--charge", type=int, default=None,
                    help="net charge; read from SMILES when --smiles is used")
    ap.add_argument("--spin", type=int, default=0, help="2S, i.e. n_alpha - n_beta")
    ap.add_argument("--scale", choices=["auto", "diverging", "sequential"],
                    default="auto",
                    help="auto picks diverging only if the surface changes sign")
    ap.add_argument("--yes", action="store_true",
                    help="proceed past the basis-size cost guard")
    ap.add_argument("--check", action="store_true",
                    help="run the structure admissibility check and exit "
                         "without computing anything")
    ap.add_argument("--force", action="store_true",
                    help="compute even if the structure check rejects")
    ap.add_argument("--require-stereo", action="store_true",
                    help="refuse a structure whose input leaves any stereo element "
                         "open (a centre, E/Z, an allene, an atropisomer or helix); "
                         "3D coordinates fix every element")
    ap.add_argument("--basis", default="def2-tzvp")
    ap.add_argument("--density-fit", action="store_true",
                    help="RI-J/K: faster SCF up to ~600 nao; moves V by <= 0.02 kcal/mol (measured)")
    ap.add_argument("--gpu", action="store_true",
                    help="SCF on GPU4PySCF (NVIDIA only); validated with --density-fit")
    ap.add_argument("--xc", default="b3lyp")
    ap.add_argument("--solvent", default="vacuum",
                    choices=sorted(SOLVENTS),
                    help="PCM continuum. The map is the potential of the "
                         "PCM-POLARISED SOLUTE only; the PCM surface charges' "
                         "own potential (the reaction field) is left out unless "
                         "--include-reaction-field. Measured under that "
                         "convention: gas->water moves the chlorobenzene "
                         "sigma-hole by -3.6 kcal/mol. Default vacuum, stated "
                         "in the output either way")
    ap.add_argument("--include-reaction-field", action="store_true",
                    help="with --solvent, add the potential of the PCM surface "
                         "charges to the map. A different quantity: it changes "
                         "analysis_key and the sign of the solvent effect on the "
                         "chlorobenzene sigma-hole (review 3 H7)")
    ap.add_argument("--iso", type=float, default=ISO_BADER)
    ap.add_argument("--spacing", type=float, default=0.26,
                    help="bohr; V_max converged to 0.04 kcal/mol at this value")
    ap.add_argument("--margin", type=float, default=5.0,
                    help="bohr of vacuum around the nuclei; below 4 risks clipping")
    ap.add_argument("--no-strict", action="store_true",
                    help="render even if the isosurface fails its integrity check")
    ap.add_argument("--cmap", default=None,
                    help="default: vik for a diverging scale, lajolla for a "
                         "sequential one (ions)")
    ap.add_argument("--force-cmap", action="store_true",
                    help="allow a diverging map on a sequential scale or vice versa")
    ap.add_argument("--vmin", type=float, default=None,
                    help="explicit lower bound for a SEQUENTIAL scale (ions)")
    ap.add_argument("--vmax", type=float, default=None,
                    help="explicit upper bound for a SEQUENTIAL scale (ions)")
    ap.add_argument("--lim", type=float, default=None,
                    help="range in kcal/mol: symmetric +/-LIM on a diverging "
                         "scale. Omitting it auto-scales to this molecule, "
                         "which makes molecules incomparable")
    ap.add_argument("--elev", type=float, default=20)
    ap.add_argument("--azim", type=float, default=172)
    ap.add_argument("--size", type=int, default=700)
    ap.add_argument("--ambient", type=float, default=0.62)
    ap.add_argument("--out", default="esp.png")
    ap.add_argument("--html", help="also write an interactive 3D view (needs plotly)")
    ap.add_argument("--npz", help="also save the surface (verts, faces, V, atoms) "
                                  "so it can be re-rendered without an SCF")
    ap.add_argument("--json", help="also write the settings and results")
    ap.add_argument("--sites", help='JSON {"by": "map"|"index", "groups": [{label, atoms}]}: '
                                    "reaction sites to report instead of one per heavy "
                                    "atom; atoms by atom-map number or by atom index in "
                                    "file order (heavy atoms only), '3+H' adds 3's hydrogens")
    ap.add_argument("--ensemble", metavar="K|supplied",
                    help="compute a conformer ensemble (docs/ensemble-spec.md): K members "
                         "generated from --smiles or a one-record --file, or 'supplied' for "
                         "every record of a multi-record --file. Writes --ensemble-dir")
    ap.add_argument("--ensemble-dir", default="ensemble",
                    help="where the members and ensemble.json go (default ./ensemble)")
    ap.add_argument("--subject", help="an opaque label copied into the ensemble record")
    ap.add_argument("--n-embed", type=int, default=None,
                    help=f"conformers embedded before selection (default {N_EMBED})")
    ap.add_argument("--weight", choices=("none", "dft", "mmff"), default="none",
                    help="ensemble statistics weighting: none, or dft (Boltzmann over "
                         "members' SCF energies, needs --optimize); mmff is refused")
    a = ap.parse_args()

    if a.selftest:
        raise SystemExit(selftest())
    if a.html:
        try:                        # fail before the SCF, not after it
            import plotly  # noqa: F401
        except ImportError:
            raise SystemExit("--html needs plotly: pip install plotly") from None
    if a.optimize:
        try:                        # same reason: the optimiser runs AFTER the first SCF
            import berny  # noqa: F401  (pyberny; pyscf.geomopt.berny_solver needs it)
        except ImportError:
            raise SystemExit("--optimize needs pyberny: pip install 'espmap[opt]' "
                             "(or pip install pyberny)") from None
    if a.geometry_origin is not None:
        if not (a.file or a.atoms) or a.smiles:
            raise SystemExit("--geometry-origin describes supplied coordinates; it "
                             "needs --file or --atoms (SMILES geometries are "
                             "generated here and labelled accordingly)")
        if declared_geometry_method(a.geometry_origin) is None:
            raise SystemExit(f"--geometry-origin {a.geometry_origin!r} is not a "
                             f"recognised origin; use a geometry_method label, e.g. "
                             f"'dft:b3lyp/def2-tzvp/water', 'mmff94s', 'etkdg_mmff94s' "
                             f"or 'idealised'")
    if a.include_reaction_field and a.solvent == "vacuum":
        raise SystemExit("--include-reaction-field needs --solvent: in the gas "
                         "phase there is no reaction field to add")
    if a.lim == 0.0:
        raise SystemExit("--lim 0 is not a range")
    err = cmap_preflight(a.scale, a.cmap, a.force_cmap, available=set(build_maps()))
    if err:
        raise SystemExit(err)
    if a.ensemble is not None:
        raise SystemExit(ensemble_main(a, sys.argv[1:]))

    charge, spin, i_sub = a.charge or 0, a.spin, 6
    sh_reason = None
    pre_opt_sha1 = None
    gi = None
    if a.smiles and a.file:
        raise SystemExit("--smiles and --file are mutually exclusive")

    # --atoms and --molecule coordinates are gated too (review 4 N3): their
    # bonds are perceived from the coordinates, as for an XYZ file.
    atoms_spec = (None if (a.smiles or a.file) else
                  a.atoms or monosubstituted_benzene(*MOLECULES[a.molecule]))
    if a.smiles or a.file or atoms_spec:
        probe, probs = parse_for_check(smiles=a.smiles, path=a.file,
                                       charge=a.charge or 0, record=a.record,
                                       atoms=atoms_spec)
        if probe is None:
            print_check(BLOCK, probs, a.smiles or str(a.file or "--atoms"))
            raise SystemExit(1)
        from rdkit import Chem
        verdict, findings = check_structure(Chem.RemoveHs(probe), a.basis,
                                            spin=a.spin, maps_from=probe,
                                            smiles=a.smiles, charge=a.charge,
                                            require_stereo=a.require_stereo)
        print_check(verdict, findings, Chem.MolToSmiles(Chem.RemoveHs(probe)))
        if verdict == BLOCK and not a.force:
            raise SystemExit("structure rejected; fix the drawing, or pass "
                             "--force to compute anyway")
        if a.check:
            raise SystemExit(0 if verdict != BLOCK else 1)

    from rdkit import Chem as _C
    approved = _C.MolToSmiles(_C.RemoveHs(probe))
    gate = gate_report(verdict, findings, a.force)

    if a.file:
        try:
            spec, gi = from_file(a.file, n_confs=a.nconfs, seed=a.seed,
                                 charge=a.charge or 0, record=a.record)
        except ValueError as e:              # e.g. H_COUNT_MISMATCH: refuse, no traceback
            raise SystemExit(f"structure rejected: {e}") from None
        print(f"{a.file}  ->  {gi['formula']}, charge {gi['charge']:+d}"
              + (f"  (record {gi['record']['index']} of {gi['record']['of']})"
                 if gi["record"]["of"] > 1 else ""))
        print(f"  SMILES as read: {gi['smiles']}")
        print(f"  geometry: {gi['source']}")
        d = gi.get("declared_geometry")
        d_label = declared_geometry_method(d) if d else None
        if a.geometry_origin and d_label and \
                d_label != declared_geometry_method(a.geometry_origin):
            # the file's own declaration wins; a disagreeing flag is refused,
            # before any compute, rather than silently overriding it
            raise SystemExit(f"--geometry-origin {a.geometry_origin!r} contradicts the "
                             f"file's own declaration {d!r} ({d_label}); drop the flag, "
                             f"or fix the file's property")
        if d and not a.geometry_origin and d_label is None:
            print(f"note: the file declares its geometry as {d!r}, which is not a "
                  f"recognised origin; it is keyed as undeclared. Pass "
                  f"--geometry-origin to state it.", file=sys.stderr)
        if "DISCARDED" in gi["source"]:
            print("WARNING: this file is a FLAT 2D depiction, not a geometry. The "
                  "drawn layout has been replaced by a generated 3D conformer, so "
                  "the map does NOT reflect the coordinates in the file.",
                  file=sys.stderr)
    elif a.smiles:
        spec, gi = _mod_geometry.from_smiles(a.smiles, n_confs=a.nconfs, seed=a.seed)
        print(f"SMILES {a.smiles}  ->  {gi['formula']}, charge {gi['charge']:+d}, "
              f"{gi['forcefield']}")
        print(f"  {gi['n_converged']}/{gi['n_embedded']} conformers converged, "
              f"seed 0x{gi['seed']:x}")
    verified, computed, mapped_ok = None, None, None
    if gi is not None:
        # The gate inspected a separately parsed object. Check that the
        # COORDINATES about to be computed are the structure it approved --
        # otherwise the gate is a seal over a copy. Comparing gi["smiles"]
        # did not do this: it is the input string, or the reader's own output
        # (review 3, H2).
        kept = gi["source"].startswith("file 3D coordinates used as-is")
        if a.optimize and optimize_would_move_supplied(gi) and not a.force:
            # checked before any compute: optimising a supplied pose discards
            # exactly what the pose was for (its placement in an environment)
            raise SystemExit("--optimize would move the coordinates this file "
                             "supplied (a pose or reference geometry). Drop "
                             "--optimize to compute the file's geometry, or "
                             "pass --force to optimise it anyway")
        if approved is not None:
            verified, computed, mapped_ok = check_identity(
                spec, probe, approved, kept, a.force, "before the SCF")
        if a.charge is None:
            charge = gi["charge"]
        elif a.charge != gi["charge"]:
            print(f"WARNING: --charge {a.charge} overrides the structure's formal "
                  f"charge {gi['charge']:+d}", file=sys.stderr)
        if gi["n_rot"] >= 1 and "as-is" not in gi["source"]:
            print(conformer_note(gi["n_rot"], gi["e_spread"]), file=sys.stderr)
        sym = [t.split()[0] for t in spec.split(";")]
        # F is deliberately excluded: fluorine is too electronegative to form
        # a sigma-hole, so reporting a "V_max on the F cap" invites a reader
        # to read noise as a halogen-bond donor.
        hal = [i for i, s in enumerate(sym) if s in ("Cl", "Br", "I")]
        i_sub = hal[0] if len(hal) == 1 else None
        if len(hal) > 1:
            sh_reason = "more than one Cl/Br/I"
        elif i_sub is None and "F" in sym:
            sh_reason = "fluorine does not form one"
            print("note: fluorine present; no sigma-hole is reported because F "
                  "does not form one.", file=sys.stderr)
    else:                           # --atoms / --molecule: gated above
        spec = atoms_spec
        # the coordinates are the input, so verify against them as given
        verified, computed, mapped_ok = check_identity(
            spec, probe, approved, True, a.force, "before the SCF")
        if a.atoms:
            i_sub, sh_reason = None, "input has no halogen index (--atoms)"
        else:
            i_sub = None if a.molecule == "benzene" else 6

    site_groups, sites_by = None, None
    if a.sites:                     # resolved now, so a bad file costs no SCF
        rows = [t.split() for t in spec.split(";")]
        maps = ({x.GetIdx(): x.GetAtomMapNum() for x in gi["mol"].GetAtoms()
                 if x.GetAtomMapNum()} if gi is not None else None)
        try:
            sites_by, site_groups = resolve_site_groups(
                load_site_groups(a.sites), [r[0] for r in rows],
                np.array([[float(v) for v in r[1:4]] for r in rows]), maps)
        except (OSError, ValueError) as e:
            raise SystemExit(f"--sites {a.sites}: {e}") from None

    natm, nao = _mod_electronic.estimate_cost(spec, a.basis, charge, spin)
    print(f"{natm} atoms, {nao} basis functions in {a.basis}")
    if nao > NAO_REFUSE and not a.yes:
        raise SystemExit(f"{nao} basis functions exceeds the {NAO_REFUSE} guard; "
                         f"an SCF this size is hours, not seconds. Use a smaller "
                         f"basis, or pass --yes.")
    if nao > NAO_WARN:
        print(f"WARNING: {nao} basis functions; expect many minutes of SCF "
              f"(253 nao took 165 s on one core).", file=sys.stderr)

    solv = None if a.solvent == "vacuum" else a.solvent
    mol, mf = _mod_electronic.run_scf(spec, basis=a.basis, xc=a.xc, charge=charge, spin=spin,
                      density_fit=a.density_fit, gpu=a.gpu,
                      solvent=solv)
    if a.optimize:
        from pyscf.geomopt.berny_solver import optimize as _opt
        print("optimising geometry...", flush=True)
        if a.gpu:
            # run_scf hands back a CPU object, so berny's gradients are CPU
            print("note: --optimize --gpu: each SCF runs on the GPU, but the "
                  "geometry gradients run on the CPU.", file=sys.stderr)
        pre_opt_sha1 = geometry_record(mol, charge, spin)["sha1"]
        mol = _opt(mf, maxsteps=50)
        spec = "; ".join(
            f"{mol.atom_symbol(i)} "
            f"{mol.atom_coord(i)[0] * BOHR:.6f} {mol.atom_coord(i)[1] * BOHR:.6f} "
            f"{mol.atom_coord(i)[2] * BOHR:.6f}" for i in range(mol.natm))
        if approved is not None:
            # the coordinates PySCF now receives are not the ones checked
            # (invariant 3): a proton can move, e.g. a gas-phase zwitterion.
            # reference=False: optimisation legitimately moves a file's atoms
            verified, computed, mapped_ok = check_identity(
                spec, probe, approved, False, a.force, "after --optimize")
        mol, mf = _mod_electronic.run_scf(spec, basis=a.basis, xc=a.xc, charge=charge,
                          density_fit=a.density_fit, gpu=a.gpu,
                          spin=spin, solvent=solv)
    dm = total_dm(mf)
    print(f"SCF {mf.e_tot:.6f} Ha, {mol.nao} basis functions, {a.xc}/{a.basis}, "
          f"{'PCM ' + a.solvent if solv else 'GAS PHASE'}"
          + (f", UNRESTRICTED (spin={spin}, <S^2>={mf.spin_square()[0]:.3f})"
             if spin else ""))
    electronic = electronic_report(mf, charge, solv)
    for p in electronic["problems"]:
        print(f"WARNING: {p}", file=sys.stderr)

    verts, faces, diag = extract_surface(mol, dm, a.spacing, iso=a.iso,
                                         margin=a.margin, strict=not a.no_strict)
    print(f"grid {diag['grid']}, {diag['n_verts']:,} vertices, chi={diag['chi']} "
          f"({'closed' if diag['closed'] else 'OPEN'}, genus {diag['genus']}, "
          f"{diag['components']} piece(s)), max rho on a box face {diag['face_max_rho']:.1e}")
    # F3: diagnostic only. This number moves -5%..+7% with grid spacing while
    # V_max moves 0.5%, and is IDENTICAL between def2-SVP and def2-TZVP where
    # V_max moves 3.5 kcal/mol. It cannot validate the quantity of interest.
    print(f"  [diagnostic, not a check] integral rho dV = "
          f"{diag['rho_integral']:.2f} vs {diag['nelec']} electrons")

    V = esp_at_points(mol, dm, verts) * HA2KCAL
    rf_added = bool(solv and a.include_reaction_field)
    if rf_added:
        rf = reaction_field_at_points(mf, verts) * HA2KCAL
        print(f"reaction field on the surface {rf.min():+.2f} .. {rf.max():+.2f} "
              f"kcal/mol, added to V")
        V = V + rf
    print(f"V = {V.min():+.2f} .. {V.max():+.2f} kcal/mol"
          + (f"  [{SOLVENT_ESP[rf_added]}]" if solv else ""))
    sh_rec, sh_reason = sigma_hole_record(verts, V, mol, i_sub, sh_reason)
    if sh_rec is not None:
        sh = sh_rec["V_max_kcal_mol"]
        print(f"sigma-hole V_max = {float('nan') if sh is None else sh:+.2f} "
              f"kcal/mol  ({sh_rec['n_cap_vertices']} vertices in the cap)")

    vlim, kind, notes = choose_scale(V, lim=a.lim, kind=a.scale,
                                     vmin=a.vmin, vmax=a.vmax)
    cmap_name, cmap_warning = cmap_after_scf(kind, a.cmap, a.force_cmap)
    if cmap_warning:
        notes.append(cmap_warning)
    for n in notes:
        print(("WARNING: " if n.startswith("WARNING") else "note: ")
              + n.removeprefix("WARNING: "), file=sys.stderr)
    if a.lim is None and kind == "diverging":
        print(f"WARNING: no --lim given, auto-scaling to this molecule's own "
              f"extremum ({vlim[0]:+.1f} to {vlim[1]:+.1f} kcal/mol).\n"
              f"         Panels made this way are NOT comparable across "
              f"molecules. Pass --lim for any multi-panel figure.", file=sys.stderr)
    out_of_range = 100.0 * float(np.mean((V < vlim[0]) | (V > vlim[1])))
    if out_of_range > 0:
        print(f"note: {out_of_range:.1f}% of surface vertices fall outside the "
              f"scale and are clamped to the end colours")

    cmaps = build_maps()
    if cmap_name not in cmaps:
        raise SystemExit(f"--cmap must be one of {sorted(cmaps)}")
    img = render(verts, faces, V, cmaps[cmap_name], vlim, size=a.size,
                 elev=a.elev, azim=a.azim, ambient=a.ambient,
                 diffuse=1.0 - a.ambient)
    plt.imsave(a.out, img)
    print(f"wrote {a.out}  ({kind} scale {vlim[0]:+.1f} to {vlim[1]:+.1f} "
          f"kcal/mol, cmap {cmap_name})")

    g_method = geometry_method(
        source=(gi or {}).get("source"), forcefield=(gi or {}).get("forcefield"),
        atoms=bool(a.atoms and gi is None),
        molecule=a.molecule if gi is None and not a.atoms else None,
        optimize=(a.xc, a.basis, a.solvent) if a.optimize else None,
        # the file's readable declaration, else the flag (a contradiction was
        # refused above); unreadable file text does not mask a valid flag
        declared=next((x for x in ((gi or {}).get("declared_geometry"), a.geometry_origin)
                       if x and declared_geometry_method(x)), None))
    a_fields = analysis_fields(a.xc, a.basis, a.solvent, a.iso, a.spacing, a.margin,
                               a.density_fit, g_method, reaction_field=rf_added)
    r_fields = render_fields(cmap_name, kind, vlim, a.elev, a.azim, a.size, a.ambient)
    symbols = [mol.atom_symbol(i) for i in range(mol.natm)]
    label = (gi or {}).get("formula") or a.smiles or a.file or a.molecule
    P_A, coords_A = verts * BOHR, mol.atom_coords() * BOHR
    surface = surface_report(diag, a.iso)
    # an atom order forced past verify_mapping invalidates the input too
    valid = validity(gate, False if mapped_ok is False else verified, surface,
                     electronic=electronic)
    # what the coordinates are; settings.geometry said "generated by ETKDGv3"
    # even after --optimize had replaced them (review 4 N1)
    geom_source = (gi["source"] if gi is not None else
                   "supplied with --atoms" if a.atoms else
                   f"built-in idealised geometry ({a.molecule})")
    if a.optimize:
        geom_source += (f"; then optimised with {a.xc}/{a.basis}"
                        f"{', PCM ' + a.solvent if solv else ''} (pyberny)")
    # Atom maps survive --optimize: berny does not reorder atoms, and the
    # post-optimisation verify_mapping has just confirmed the order (N1).
    atom_maps = ({x.GetIdx(): x.GetAtomMapNum() for x in gi["mol"].GetAtoms()
                  if x.GetAtomMapNum()} if gi is not None else None)
    if gi is not None and not a.optimize:
        h_source = gi["h_source"]
    else:                           # optimised, or --atoms / --molecule
        h_source = [("optimised" if a.optimize else "supplied") if s == "H" else None
                    for s in symbols]
    sites, sites_reason = sites_block(valid, P_A, faces, V, coords_A, symbols,
                                      input_reason=input_invalid_reason(gate, verified,
                                                                        mapped_ok),
                                      atom_maps=atom_maps, h_source=h_source,
                                      groups=site_groups, source=f"caller:{sites_by}")
    valid["sites"] = sites is not None
    if sites is not None:
        generated = gi is not None and "generated" in gi["source"]
        if a.optimize:
            relaxation = f"{a.xc}/{a.basis} (pyberny), all atoms, isolated molecule"
        elif generated:
            relaxation = f"ETKDGv3 + {gi['forcefield']}, all atoms, isolated molecule"
        elif gi is not None and gi["forcefield"] not in (None, "none"):
            relaxation = f"{gi['forcefield']}, isolated molecule"
        else:
            relaxation = "none"
        n_rot = gi["n_rot"] if gi is not None else None
        sites.update(site_context(
            solvent_esp=a_fields["solvent_esp"],
            heavy_atoms=("optimised" if a.optimize else
                         "generated" if generated else "supplied_frozen"),
            h_source=h_source, relaxation=relaxation, n_rot=n_rot, surface=surface,
            identity=dict(chemical_smiles=computed,
                          # the input's mapped structure; verify_mapping checked
                          # the geometry against it atom by atom
                          mapped_smiles=approved if atom_maps else None,
                          chemical_match=verified, mapped_match=mapped_ok),
            budget=budget_rows(basis=a.basis, solvent=solv, charge=charge, n_rot=n_rot,
                               geometry_method=g_method)))
    if a.html:
        esp_figure(verts, faces, V, symbols, mol.atom_coords(), cmaps[cmap_name],
                   vlim, title=f"{label} · {a.xc}/{a.basis}", kind=kind).write_html(
            a.html, include_plotlyjs=True)
        print(f"wrote {a.html}  (interactive 3D)")
    if a.npz:
        import json
        # the atom owning each triangle, per partition rule: enough to colour
        # or regroup by site without another SCF. Only when the record has a
        # site table (tri_atom_arrays).
        tri_atom = tri_atom_arrays(valid["sites"], P_A, faces, coords_A, symbols)
        maps = np.array([(atom_maps or {}).get(i, 0) for i in range(len(symbols))])
        np.savez_compressed(a.npz, verts=verts, faces=faces, V=V,
                            symbols=np.array(symbols), coords=mol.atom_coords(),
                            vlim=np.array(vlim), kind=kind, cmap=cmap_name,
                            units="coords, verts: bohr; V, vlim: kcal/mol",
                            xc=a.xc, basis=a.basis, solvent=a.solvent,
                            solvent_esp=str(a_fields["solvent_esp"]), iso=a.iso,
                            analysis_key=record_key(a_fields),
                            render_key=record_key(r_fields),
                            validity=json.dumps(valid),
                            surface_problems=json.dumps(list(diag["problems"])),
                            geometry_sha1=geometry_record(mol, charge, spin)["sha1"],
                            atom_maps=maps, **tri_atom)
        print(f"wrote {a.npz}  (surface, bohr; V in kcal/mol)")
    if a.json:
        import json
        rec = dict(
            schema=RECORD_SCHEMA,           # docs/record-schema.json; not hashed
            validity=valid,
            analysis_key=record_key(a_fields), render_key=record_key(r_fields),
            key_fields=dict(analysis=a_fields, render=r_fields),
            geometry=dict(geometry_record(mol, charge, spin),
                          optimised_from_sha1=pre_opt_sha1,
                          # the approved structure's bonds in this atom order,
                          # only when verify_mapping confirmed that order (A1)
                          bonds=record_bonds(probe) if mapped_ok else None),
            input=dict(smiles=a.smiles, file=a.file,
                       record=(gi or {}).get("record"),
                       # the structure the gate saw; "approved" only if it passed
                       gate_smiles=approved,
                       approved_smiles=approved if not (gate and gate["forced"]) else None,
                       gate=gate,
                       computed_smiles=computed, structure_verified=verified,
                       formula=(gi or {}).get("formula"), charge=charge, spin=spin),
            settings=dict(xc=a.xc, basis=a.basis, solvent=a.solvent,
                          solvent_esp=a_fields["solvent_esp"],
                          include_reaction_field=rf_added,
                          density_fit=a.density_fit, gpu=a.gpu,
                          gpu_validated=(not gpu_untested(spin, solv, a.density_fit)
                                         if a.gpu else None),
                          iso=a.iso,
                          spacing_bohr=a.spacing, margin_bohr=a.margin,
                          grids_level=int(mf.grids.level), conv_tol=float(mf.conv_tol),
                          seed=a.seed, nconfs=a.nconfs,
                          optimize=a.optimize, geometry=geom_source),
            results=dict(e_tot_Ha=float(mf.e_tot), nao=int(mol.nao),
                         dipole=dipole_about_nuclear_centre(mol, dm),
                         V_min_kcal_mol=float(V.min()), V_max_kcal_mol=float(V.max()),
                         sigma_hole=sh_rec, sigma_hole_reason=sh_reason,
                         electronic=electronic,
                         n_verts=int(diag["n_verts"]), surface=surface,
                         surface_stats=area_stats(P_A, faces, V),
                         gipf=gipf_stats(P_A, faces, V)),
            sites=sites, sites_reason=sites_reason,
            scale=dict(kind=kind, vmin=float(vlim[0]), vmax=float(vlim[1]),
                       sign_change_ratio=sign_change_ratio(V),
                       sign_change_threshold=SIGN_CHANGE_MIN,
                       cmap=cmap_name, cmap_requested=a.cmap,
                       cmap_substituted=bool(cmap_warning),
                       cmap_forced=bool(a.cmap and a.force_cmap),
                       **scale_provenance(kind, a.lim, a.vmin, a.vmax)),
            provenance=_mod_records.provenance(),
            caveat=("Measured error budget (README): basis def2-SVP -> "
                    "def2-TZVPP moves the chlorobenzene sigma-hole by +3.54 "
                    "kcal/mol; solvent gas -> water by -3.60. Quote numbers only "
                    "against those margins."))
        with open(a.json, "w", encoding="utf-8", newline="\n") as f:
            json.dump(rec, f, indent=2)
        print(f"wrote {a.json}")

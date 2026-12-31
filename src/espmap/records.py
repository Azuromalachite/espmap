"""Code identity, provenance, geometry metadata, and record field builders."""

import os

import numpy as np

from espmap import constants as _mod_constants
from espmap.constants import (
    AU2DEBYE,
    BLOCK,
    BOHR,
    CONTRACT_BY_RELEASE,
    GEOMETRY_SHA1_COVERS,
    SOLVENT_ESP,
    basis_key,
)

# Updated by the root esp_map.py facade (and monkeypatch tests).
_SOURCE_FILE = __file__


def surface_definition(iso):
    """Every area and value in a record is on this surface. It is the
    electron-density isosurface, NOT a solvent-accessible surface."""
    return dict(property="electron_density", isovalue_e_bohr3=float(iso))


def surface_report(diag, iso):
    """The surface-integrity block of --json.

    Review 3 H4: the JSON kept only chi, and chi = -2 is what a clipped surface
    run with --no-strict gives AND what a valid folded genus-2 surface gives.
    A downstream reader could not tell a 23 %-wrong V_min from a good one.
    """
    return dict(definition=surface_definition(iso),
                closed=bool(diag["closed"]), open_edges=int(diag["open_edges"]),
                nonmanifold_edges=int(diag["nonmanifold_edges"]),
                components=int(diag["components"]), genus=diag["genus"],
                chi=int(diag["chi"]), face_max_rho=float(diag["face_max_rho"]),
                margin_bohr=float(diag["margin"]), strict=bool(diag["strict"]),
                problems=list(diag["problems"]), valid=not diag["problems"])


def gate_report(verdict, findings, forced):
    """The structure-gate block of --json: what the gate said, and whether it
    was overridden. Review 3 H4: a structure REJECTED by the gate and computed
    with --force was written out as `approved_smiles`."""
    return dict(verdict=verdict, forced=bool(forced and verdict == BLOCK),
                findings=[[sev, code] for sev, code, *_ in findings])


def scale_provenance(kind, lim=None, vmin=None, vmax=None):
    """Where the colour limits came from, and whether the user fixed them.

    Fixed means another molecule run with the same flags maps a colour to the
    same kcal/mol. It says nothing about the numbers: review 3 H6 found it
    named "comparable" across def2-SVP vs TZVP and gas vs PCM; whether numbers
    compare is analysis_key, whether pictures do is render_key. The first
    --json marked every sequential scale comparable; an auto-scaled one (acetate
    -170..-80 next to another anion at -130..-30) is not. --lim only fixes a
    DIVERGING scale; --vmin/--vmax only fix a SEQUENTIAL one, and only as a
    pair (choose_scale ignores the others for that kind).
    """
    if kind == "diverging":
        fixed = lim is not None
    else:
        fixed = vmin is not None and vmax is not None
    return dict(source="user" if fixed else "auto", colour_scale_fixed=fixed)


def monosubstituted_benzene(sub,c_sub, rcc=1.390, rch=1.080):
    """Idealised planar C6H5X. NOT an optimised geometry.

    Measured dV_max/dR ~ -14 kcal/mol per Angstrom for the chlorobenzene
    sigma-hole, so a 0.01 A geometry error costs ~0.15 kcal/mol. The built-in
    C-Cl 1.740 is within 0.001 A of the microwave value, which is luck rather
    than method -- pass --atoms with an optimised geometry for real work.
    """
    out = [("C", (rcc * np.cos(np.radians(60 * i)),
                  rcc * np.sin(np.radians(60 * i)), 0.0)) for i in range(6)]
    out.append((sub, (rcc + c_sub, 0.0, 0.0)))
    out += [("H", ((rcc + rch) * np.cos(np.radians(60 * i)),
                   (rcc + rch) * np.sin(np.radians(60 * i)), 0.0))
            for i in range(1, 6)]
    return "; ".join(f"{s} {a:.4f} {b:.4f} {c:.4f}" for s, (a, b, c) in out)


def sigma_axis_partner(coords, i_sub):
    """The atom the sigma-hole axis runs from: the substituent's nearest atom.
    One function so the JSON's i_bond is the atom sigma_hole actually used."""
    d = np.linalg.norm(coords - coords[i_sub], axis=1)
    d[i_sub] = np.inf
    return int(d.argmin())


def dipole_about_nuclear_centre(mol, dm):
    """Dipole (Debye) about the centre of nuclear charge, and that centre (A).

    Review 3 H6: PySCF's dip_moment takes the origin at (0,0,0), and for a
    charged species the dipole depends on the origin -- acetate gave 6.42 D as
    embedded and 30.35 D translated by 5 A, same energy. About the centre of
    nuclear charge the nuclear term vanishes and the value moves with the
    molecule. For a neutral molecule it equals the origin-free dipole.
    """
    Z = mol.atom_charges().astype(float)
    centre = Z @ mol.atom_coords() / Z.sum()
    with mol.with_common_orig(centre):
        r = mol.intor_symmetric("int1e_r", comp=3)
    mu_au = -np.einsum("xij,ji->x", r, np.asarray(dm))
    mu = mu_au * AU2DEBYE
    return dict(vector_D=[float(x) for x in mu], magnitude_D=float(np.linalg.norm(mu)),
                origin=dict(kind="centre_of_nuclear_charge",
                            xyz_angstrom=[float(x) for x in centre * BOHR]))


def record_key(fields):
    """sha1 of the canonical JSON of fields: equal keys, equal fields."""
    import hashlib
    import json
    return hashlib.sha1(json.dumps(fields, sort_keys=True).encode()).hexdigest()


def geometry_record(mol, charge, spin):
    """The coordinates actually computed, in PySCF atom order (review 3 H14:
    the JSON had none, and ETKDG output depends on the RDKit version, so a
    seed is not a substitute). Full float precision, so feeding the record
    back through --atoms reproduces V; the sha1 is taken at %.8f so it does
    not depend on how a float happens to be printed.

    The sha1 covers the nuclei only (symbols and positions), not charge or
    spin: an anion and a radical on the same nuclei share it, and differ in
    the calculation. No atom maps here; the site block carries those."""
    syms = [mol.atom_symbol(i) for i in range(mol.natm)]
    xyz = mol.atom_coords() * BOHR
    canon = "\n".join(f"{s} {x:.8f} {y:.8f} {z:.8f}" for s, (x, y, z) in zip(syms, xyz))
    return dict(symbols=syms, xyz_angstrom=[[float(c) for c in r] for r in xyz],
                sha1=_sha1(canon), sha1_covers=GEOMETRY_SHA1_COVERS,
                charge=int(charge), spin=int(spin))


def atoms_from_geometry(geom):
    """--atoms string for a JSON geometry block: the way to recompute a record."""
    return "; ".join(f"{s} {x!r} {y!r} {z!r}"
                     for s, (x, y, z) in zip(geom["symbols"], geom["xyz_angstrom"]))


def reproduce_argv(rec):
    """Command-line arguments that recompute a JSON record from its own
    coordinates under the same analysis_key (review 5 R6): the atoms, the
    settings the key hashes, and the record's geometry_method declared with
    --geometry-origin, since --atoms alone is keyed "undeclared"."""
    s, inp = rec["settings"], rec["input"]
    argv = ["--atoms", atoms_from_geometry(rec["geometry"]),
            "--charge", str(inp["charge"]), "--spin", str(inp["spin"]),
            "--xc", s["xc"], "--basis", s["basis"], "--solvent", s["solvent"],
            "--iso", repr(s["iso"]), "--spacing", repr(s["spacing_bohr"]),
            "--margin", repr(s["margin_bohr"]),
            "--geometry-origin", rec["key_fields"]["analysis"]["geometry_method"]]
    if s["density_fit"]:
        argv.append("--density-fit")
    if s["include_reaction_field"]:
        argv.append("--include-reaction-field")
    return argv


def _sha1(text):
    import hashlib
    return hashlib.sha1(text.encode()).hexdigest()


def code_identity():
    """Which espmap produced a number. Review 3 H14: `git rev-parse HEAD` was
    null outside git, reported a clean HEAD for an edited tree, and inside
    someone else's repository would report THEIR commit. Now the commit is
    taken only if this very file is tracked there, with --dirty, and
    "unknown" otherwise -- never a clean commit by default.

    Review 5 R18: espmap_version was the INSTALLED metadata, which names
    whatever espmap distribution the interpreter holds, not the file that
    ran: every P3 record said 0.1.0 (a stale editable install) from 0.1.2
    code. It is now __version__ of this module; the installed metadata is
    kept, under its own name, as installed_distribution_version."""
    import subprocess
    from importlib import metadata
    try:
        installed = metadata.version("espmap")
    except metadata.PackageNotFoundError:
        installed = None
    here = os.path.dirname(os.path.abspath(_SOURCE_FILE))
    code = "unknown"
    try:
        tracked = subprocess.run(["git", "ls-files", "--error-unmatch",
                                  os.path.basename(_SOURCE_FILE)], cwd=here,
                                 capture_output=True, text=True, timeout=10)
        if tracked.returncode == 0:
            d = subprocess.run(["git", "describe", "--always", "--dirty", "--abbrev=12"],
                               cwd=here, capture_output=True, text=True, timeout=10)
            code = d.stdout.strip() or "unknown"
    except (OSError, subprocess.SubprocessError):
        pass
    return dict(espmap_version=_mod_constants.__version__, code=code,
                installed_distribution_version=installed)


def record_contract(rec):
    """The contract of the release that wrote rec, or None (a dev build, an
    unknown version, or v0.2.x)."""
    return CONTRACT_BY_RELEASE.get((rec.get("provenance") or {}).get("espmap_version"))


def _build(rec):
    """(espmap_version, code) when the code identifies one build, else None."""
    prov = rec.get("provenance") or {}
    code = prov.get("code")
    if not code or code == "unknown" or str(code).endswith("-dirty"):
        return None
    return prov.get("espmap_version"), code


def provenance():
    """Versions and threads that move results, for --json (review 3 H14)."""
    import platform
    from importlib import metadata

    def ver(dist):
        try:
            return metadata.version(dist)
        except metadata.PackageNotFoundError:
            return None
    from pyscf import lib
    blas = None
    try:
        from threadpoolctl import threadpool_info
        blas = [dict(api=p.get("internal_api"), version=p.get("version"),
                     threads=p.get("num_threads")) for p in threadpool_info()
                if p.get("user_api") == "blas"]
    except ImportError:
        pass
    return dict(**code_identity(), python=platform.python_version(),
                numpy=np.__version__, scipy=ver("scipy"),
                scikit_image=ver("scikit-image"), pyscf=ver("pyscf"),
                rdkit=ver("rdkit"), matplotlib=ver("matplotlib"),
                threads=int(lib.num_threads()), blas=blas)


def analysis_fields(xc, basis, solvent, iso, spacing, margin, density_fit, geometry_method,
                    reaction_field=False):
    """What makes two records' NUMBERS comparable (spec section 5). Colour
    settings are deliberately absent: review 3's single compare_key would
    have called two identical calculations incomparable over a colormap.

    Normalised first, since PySCF is case-insensitive: def2-TZVP and
    def2-tzvp are one calculation and must get one key. Site and partition
    schema versions are NOT here: they cannot change a global V_min, and the
    site block carries its own schema.

    geometry_method (see geometry_method()) is how the coordinates were
    made. Review 4 N2: it was absent, yet on small anions it is the largest
    measured axis (MMFF vs DFT up to 6.5 kcal/mol, above the basis row).

    margin is the box margin, which places the grid lattice. Review 7 R7-6:
    it was absent, and at 0.26 bohr margins 5.0 / 5.13 / 5.20 moved butanol's
    V_min by 0.13 and a chlorobenzene site mean by 0.20 kcal/mol under one
    key. Every key changed with it: v0.3 records do not compare with v0.2."""
    solv = None if solvent is None or solvent.lower() == "vacuum" else solvent.lower()
    return dict(xc=xc_key(xc), basis=basis_key(basis), solvent=solv,
                solvent_esp=SOLVENT_ESP[bool(reaction_field)] if solv else None,
                spacing_bohr=float(spacing), margin_bohr=float(margin),
                density_fit=bool(density_fit),
                geometry_method=geometry_method,
                surface_definition=surface_definition(iso))


# display name -> the PySCF spelling that defines it. "b3lyp" is pinned to
# b3lypg (VWN-RPA, PySCF's default and Gaussian's B3LYP), so a site that sets
# B3LYP_WITH_VWN5 records its "b3lyp" as "b3lyp5", not under our name.
_XC_NAMES = (("hf", "hf"), ("b3lyp", "b3lypg"), ("b3lyp5", "b3lyp5"),
             ("pbe0", "pbe0"), ("pbe", "pbe"), ("blyp", "blyp"), ("bp86", "bp86"),
             ("tpss", "tpss"), ("m062x", "m06-2x"), ("m06", "m06"),
             ("camb3lyp", "cam-b3lyp"), ("wb97x", "wb97x"))


def _xc_resolved(xc):
    """The functional PySCF will run for xc, in a hashable canonical form:
    the hybrid coefficients and the sorted (libxc id, weight) terms."""
    from pyscf.dft import libxc
    hyb, fns = libxc.parse_xc(xc)
    r = lambda v: round(float(v), 12)  # noqa: E731
    return (tuple(r(h) for h in hyb), tuple(sorted((int(i), r(w)) for i, w in fns)))


def xc_name(xc):
    """The display name of the functional xc resolves to, or None."""
    want = _xc_resolved(xc)
    for name, spelling in _XC_NAMES:
        try:
            if _xc_resolved(spelling) == want:
                return name
        except Exception:               # a name this PySCF build lacks
            continue
    return None


def xc_key(xc):
    """One key per functional. Review 5 R6: the key hashed xc.lower(), so
    b3lyp, b3lypg and HYB_GGA_XC_B3LYP (one functional, one energy) got three
    keys, and B3LYP_WITH_VWN5 changed what "b3lyp" meant under one key.
    A functional without a display name is keyed by its resolved libxc form."""
    name = xc_name(xc)
    if name:
        return name
    (a, b, w), fns = _xc_resolved(xc)
    return f"libxc:hyb({a:g},{b:g},{w:g})" + "".join(f"+{i}*{c:g}" for i, c in fns)


def _dft_label(xc, basis, solvent):
    """dft:<xc>/<basis_key>[/<solvent>], or None if PySCF cannot read xc. A
    display name is kept as written, so a label reads the same everywhere."""
    solv = None if solvent in (None, "vacuum") else solvent.lower()
    # Review 6 S20: the display name of what xc RESOLVES to, as xc_key gives,
    # so a site setting B3LYP_WITH_VWN5 labels "b3lyp" geometries b3lyp5
    try:
        xc = xc_name(xc) or xc
    except Exception:
        return None
    return f"dft:{xc.lower()}/{basis_key(basis)}" + (f"/{solv}" if solv else "")


_FORCE_FIELDS = {"mmff94s": "mmff94s", "mmff94": "mmff94", "uff": "uff"}


# every label geometry_method() emits besides dft:..., each with an optional
# hydrogen suffix for a file whose hydrogens were added here
_BASE_LABELS = (*_FORCE_FIELDS, "etkdg_mmff94s", "etkdg_uff", "idealised", "undeclared")


# origins that are a force-field or embedder guess, not a pose or a reference
# geometry: --optimize may move them (optimize_would_move_supplied)
_GENERATED_ORIGINS = ("etkdg_mmff94s", "etkdg_uff", *_FORCE_FIELDS)


def optimize_would_move_supplied(gi):
    """True when --optimize would replace coordinates a file supplied as a pose
    or a reference geometry, which main refuses without --force. A file that
    declares a generated origin (an ETKDG or force-field geometry, as every
    member file of a generated ensemble does) is neither, and --weight dft
    needs those members optimised (E11, found by the v0.3.0 acceptance run:
    every generated member was refused)."""
    if not (gi or {}).get("source", "").startswith("file 3D coordinates used as-is"):
        return False
    label = declared_geometry_method(gi.get("declared_geometry") or "") or ""
    return label.split("+")[0] not in _GENERATED_ORIGINS


_H_SUFFIXES = ("+mmff94s_h", "+added_h")


def declared_geometry_method(text):
    """Normalise a declared geometry origin to the geometry_method vocabulary,
    or None when it cannot be read.

    Accepts every label geometry_method() emits ("dft:b3lyp/def2tzvp/water",
    "mmff94s", "etkdg_mmff94s", "undeclared+mmff94s_h", "idealised"), so a
    record re-run from its own coordinates keeps its key (reproduce_argv,
    review 5 R6), and the free text bench/fixture_geometries.py writes
    ("B3LYP/def2-TZVP, PCM water, Cartesian BFGS ..."; "MMFF94s conformer 4
    of 100 ...")."""
    import re
    t = (text or "").strip()
    if not t:
        return None
    low = t.lower()
    suffix = next((s for s in _H_SUFFIXES if low.endswith(s)), "")
    core = low[:len(low) - len(suffix)]
    if re.fullmatch(r"dft:[a-z0-9_\-]+/[a-z0-9()*+,_\-]+(/[a-z0-9_\-]+)?", core):
        xc, rest = core[4:].split("/", 1)
        basis, _, solv = rest.partition("/")
        lab = _dft_label(xc, basis, solv or None)
        return lab + suffix if lab else None
    if core in _BASE_LABELS:
        return core + suffix
    first = re.split(r"[\s,;(]", low, 1)[0]
    if first in _FORCE_FIELDS:
        return _FORCE_FIELDS[first]
    m = re.match(r"([a-z0-9\-]+)/([a-z0-9()*+_\-]+)(?:\s*,\s*pcm\s+([a-z0-9_\-]+))?", low)
    if m and not m.group(1).startswith(tuple(_FORCE_FIELDS)):
        return _dft_label(m.group(1), m.group(2), m.group(3))
    return None


def geometry_method(source=None, forcefield=None, atoms=False, molecule=None,
                    optimize=None, declared=None):
    """How the computed coordinates were made, as one normalised label.

    source/forcefield are from_smiles/from_file's info["source"] and
    info["forcefield"]; atoms and molecule mark --atoms and --molecule
    runs; optimize is (xc, basis, solvent) when --optimize replaced the
    coordinates, which then decides the label on its own; declared is a
    file's or --geometry-origin's declared origin (declared_geometry_method).

    Review 5 R1: every kept file geometry was "file_frozen", so a DFT-geometry
    fixture shared analysis_key with an MMFF file of the same molecule, on
    the axis worth up to 6.5 kcal/mol for anions. A file now says what made
    it, or is "undeclared". A file declared as DFT and an --optimize run at
    the same level share "dft:...".

    Review 5 R6: the label names the method, not the input channel. It was
    "idealised_builtin" for --molecule and "atoms_string:undeclared" for the
    same atoms through --atoms, one calculation under two keys; a record
    re-run through --atoms declares its method with --geometry-origin."""
    if optimize is not None:
        return _dft_label(*optimize)
    # text that cannot be read counts as undeclared (main warns, and checks
    # --geometry-origin before any compute)
    label = declared_geometry_method(declared) if declared else None
    if atoms:
        return label or "undeclared"
    if molecule is not None:
        return "idealised"
    if source is None:
        raise ValueError("geometry_method needs a source, --atoms or --molecule")
    if source.startswith("file 3D coordinates used as-is"):
        base = label or "undeclared"
        if "hydrogen(s) added" not in source or base.endswith(_H_SUFFIXES):
            return base
        return base + ("+mmff94s_h" if (forcefield or "").startswith("MMFF94s")
                       else "+added_h")
    if "ETKDG" in source:
        # _embed_and_minimise falls back to UFF where MMFF94s has no parameters
        return "etkdg_uff" if (forcefield or "").startswith("UFF") else "etkdg_mmff94s"
    raise ValueError(f"unrecognised geometry source: {source!r}")


def validity(gate, verified, surface, *, electronic):
    """One place a consumer reads validity from (spec section 6), never from
    stderr, chi or a filename. sites is False until a site block exists.

    input is true only if a gate RAN and passed (not forced) and the
    computed structure was not found to differ. Review 4 N3: absence of a
    gate used to read as a pass, so ungated --atoms records said true.
    electronic is false when results.electronic has problems (review 5 R3)."""
    return dict(input=gate is not None and not gate["forced"] and verified is not False,
                surface=not surface["problems"], electronic=not electronic["problems"],
                sites=False)


def render_fields(cmap, kind, vlim, elev, azim, size, ambient):
    """What makes two PICTURES share one visual scale. vlim is the resolved
    range, so two auto-scaled panels match only if their ranges do."""
    return dict(cmap=cmap, kind=kind, vmin=round(float(vlim[0]), 6),
                vmax=round(float(vlim[1]), 6), elev=float(elev), azim=float(azim),
                size=int(size), ambient=float(ambient))

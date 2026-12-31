"""Scientific colour maps, orientation rules, and automatic scale selection."""

import sys

import numpy as np


def build_maps():
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap as LSC
    m = {
        "rainbow": plt.get_cmap("jet").reversed(),
        "rgb3": LSC.from_list("rgb3", ["#e00000", "#00c000", "#0000e0"]),
        "RdBu": plt.get_cmap("RdBu"),
        "PuOr": plt.get_cmap("PuOr"),
        "pindr": LSC.from_list("pindr", ["#c23a35", "#ea8b70", "#ddd8cd",
                                         "#7f8ddc", "#2340c8"]),
    }
    try:
        from cmcrameri import cm as crm
        # Orient diverging Scientific Colour Maps so t=0 is warm and t=1 is cool
        # (Invariant 6: warm = negative = electron-rich). cmcrameri 2.0 flipped
        # broc relative to 1.x; verifying both endpoints fails closed on neither.
        for _name in ("vik", "broc", "cork"):
            _cm = getattr(crm, _name)
            _lo, _hi = _cm(0.0), _cm(1.0)
            if _lo[0] > _lo[2] and _hi[2] > _hi[0]:
                m[_name] = _cm
            elif _lo[2] > _lo[0] and _hi[0] > _hi[2]:
                m[_name] = _cm.reversed()
            else:
                raise RuntimeError(f"cmcrameri.{_name} endpoints are not warm/cool diverging")
        # sequential, for ions: no sign change to straddle, so a diverging map
        # would spend half its ramp on values the molecule never takes
        # NOT reversed: lajolla's t=0 is already its dark end, so V_min (most
        # electron-rich) renders darkest, keeping the intense = electron-rich
        # reading the diverging maps use. Verified against benzoate, where
        # V_min sits on the carboxylate O and V_max on a ring H.
        m["lajolla"] = crm.lajolla
        m["batlow"] = crm.batlow
    except ImportError:
        print("note: cmcrameri absent; vik/broc/cork/lajolla/batlow unavailable",
              file=sys.stderr)
    m["viridis"] = plt.get_cmap("viridis")
    return m


SEQUENTIAL = {"lajolla", "batlow", "viridis"}


# The minority sign must reach this fraction of the larger extremum before a
# surface counts as changing sign (review 3 H11).
SIGN_CHANGE_MIN = 0.05


def sign_change_ratio(V):
    """min(|V_min|, |V_max|) / max(...) if V spans zero, else 0.

    Review 3 H11: `V.min() < 0 < V.max()` was a knife-edge. A cation surface
    from -0.01 to +120 got a diverging +-120 scale using half the ramp, and
    from +0.01 to +120 a sequential one using all of it: 0.02 kcal/mol, far
    below the 3.5 kcal/mol basis error, decided the picture.
    """
    lo, hi = float(np.min(V)), float(np.max(V))
    if not lo < 0.0 < hi:
        return 0.0
    return min(-lo, hi) / max(-lo, hi)


def choose_scale(V, lim=None, kind="auto", vmin=None, vmax=None):
    """Decide the colour scale from the data, not from habit.

    A diverging scale symmetric about zero is right only if the surface
    actually CHANGES SIGN. For an ion it does not: benzoate runs -158.7 to
    -40.7 kcal/mol, so centring on zero maps the whole molecule to one end
    and hides 118 kcal/mol of structure. "Changes sign" means the minority
    sign reaches SIGN_CHANGE_MIN of the larger extremum (sign_change_ratio).

    Returns (vlim, kind, notes).
    """
    data_min, data_max = float(V.min()), float(V.max())
    ratio = sign_change_ratio(V)
    spans_zero = ratio > SIGN_CHANGE_MIN
    sign_txt = (f"minority sign {ratio:.3f} of the larger extremum, threshold "
                f"{SIGN_CHANGE_MIN}")
    notes = []
    if kind == "auto":
        kind = "diverging" if spans_zero else "sequential"
        if not spans_zero:
            notes.append(f"surface does not change sign appreciably ({data_min:+.1f} to "
                         f"{data_max:+.1f} kcal/mol; {sign_txt}): using a SEQUENTIAL "
                         f"scale over the actual range. A diverging scale centred on "
                         f"zero would put the whole molecule at one end of the ramp.")
    if kind == "diverging":
        if not spans_zero:
            notes.append(f"WARNING: diverging scale requested but V barely or never "
                         f"changes sign ({data_min:+.1f} to {data_max:+.1f}; {sign_txt}); "
                         f"nearly every vertex falls on one side of the midpoint colour.")
        hi = abs(lim) if lim else max(abs(data_min), abs(data_max))
        vlim = (-hi, hi)
        asym = (max(abs(data_min), abs(data_max))
                / max(min(abs(data_min), abs(data_max)), 1e-9))
        if lim is None and asym > 2.5:
            notes.append(f"range is asymmetric ({data_min:+.1f} / {data_max:+.1f}, ratio "
                         f"{asym:.1f}): symmetric limits leave part of the ramp "
                         f"unused. That is the correct trade for a signed quantity.")
    else:
        # v3 bug: --lim on a sequential scale re-imposed (-lim, +lim), i.e.
        # exactly the symmetric range this branch exists to avoid. For an
        # anion running -162..-44 that put half the ramp outside the data.
        if lim is not None:
            notes.append(f"--lim is a SYMMETRIC range for a diverging scale and "
                         f"does not apply here; ignoring it. Use --vmin/--vmax "
                         f"to set an explicit sequential range.")
        lo = data_min if vmin is None else vmin
        hi = data_max if vmax is None else vmax
        if lo >= hi:
            raise SystemExit(f"--vmin {lo} must be below --vmax {hi}")
        vlim = (lo, hi)
    return vlim, kind, notes


DEFAULT_CMAP = {"diverging": "vik", "sequential": "lajolla"}


def resolve_cmap(kind, requested=None, force=False):
    """The colormap actually used, chosen AFTER the scale kind is known.

    Review 3 H3: --cmap defaulted to 'vik' whatever the scale, so an anion's
    sequential scale was drawn with a diverging map: acetate's -80 kcal/mol end
    came out dark BLUE, the colour every caption says means positive, and the
    map's white neutral sat at -125. A note was printed and the image shipped.
    The reverse mismatch is as bad: a sequential map on a sign-changing field
    hides the sign. Both now refuse unless force (--force-cmap) is given.
    """
    if requested is None:
        return DEFAULT_CMAP[kind]
    if not force and (requested in SEQUENTIAL) != (kind == "sequential"):
        want = "a sequential map (lajolla, batlow, viridis)" if kind == "sequential" \
            else "a diverging map (vik, RdBu, PuOr, broc, cork, pindr)"
        raise ValueError(f"--cmap {requested} does not fit a {kind} scale: use {want}, "
                         f"leave --cmap out to choose automatically, or pass "
                         f"--force-cmap to draw it anyway")
    return requested


def scale_caption(kind):
    """How to read the colours, for every caption: one source, so the 3D
    colourbar and the notebook image cannot disagree (the image kept saying
    'warm = negative' on ions after the colourbar was fixed)."""
    return "warm = negative" if kind == "diverging" else "darker = more negative"


def cmap_after_scf(kind, requested=None, force=False):
    """(cmap, warning or None) once the scale kind is known from the data.

    With --scale auto the kind is only known after the SCF, which can take 15
    minutes on a C18 molecule. Refusing then would throw that work away with
    no image, JSON or NPZ written, so a mismatch falls back to the map that
    fits, says so, and the JSON records both. Where the kind IS known up front
    (--scale given), main refuses before the SCF instead (cmap_preflight).
    """
    try:
        return resolve_cmap(kind, requested, force), None
    except ValueError as e:
        fallback = DEFAULT_CMAP[kind]
        return fallback, (f"WARNING: {e}. The surface turned out {kind}, which was "
                          f"only known after the SCF, so it is drawn with "
                          f"{fallback} instead (recorded in --json).")


def cmap_preflight(scale, requested=None, force=False, available=None):
    """Every colour-map check that does not need the SCF, run before it.
    Returns an error message, or None."""
    if requested is not None and available is not None and requested not in available:
        return f"--cmap must be one of {sorted(available)}"
    if requested is not None and scale in ("diverging", "sequential"):
        try:
            resolve_cmap(scale, requested, force)
        except ValueError as e:
            return str(e)
    return None

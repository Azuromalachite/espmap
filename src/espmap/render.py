"""Z-buffer 2D surface renderer and interactive Plotly 3D mesh export."""

import numpy as np

from espmap.colormaps import scale_caption
from espmap.constants import BOHR


def look_at(elev_deg, azim_deg):
    e, a = np.radians(elev_deg), np.radians(azim_deg)
    fwd = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])
    up0 = np.array([0.0, 0.0, 1.0])
    if abs(np.dot(fwd, up0)) > 0.999:
        up0 = np.array([0.0, 1.0, 0.0])
    right = np.cross(up0, fwd)
    right /= np.linalg.norm(right)
    return np.stack([right, np.cross(fwd, right), fwd])


def render(verts, faces, scalars, cmap, vlim, size=700, elev=20, azim=172,
           ambient=0.62, diffuse=0.38, ss=3, pad=1.10,
           light_dir=(-0.35, 0.45, 0.82), bg=(1, 1, 1)):
    """Orthographic, Lambertian, no specular.

    ambient/diffuse default to a 0.62..1.0 shading span so geometry reads
    without swamping the colormap's own lightness. Specular is absent by
    design: a white highlight at an arbitrary location reads as a potential
    extremum.
    """
    M = look_at(elev, azim)
    P = verts @ M.T
    c = 0.5 * (P[:, :2].min(0) + P[:, :2].max(0))
    half = pad * 0.5 * (P[:, :2].max(0) - P[:, :2].min(0)).max()
    S = size * ss
    xy = (P[:, :2] - c) / (2 * half) * S + S / 2
    z = P[:, 2]

    v0, v1, v2 = verts[faces[:, 0]], verts[faces[:, 1]], verts[faces[:, 2]]
    fn = np.cross(v1 - v0, v2 - v0)
    vn = np.zeros_like(verts)
    for k in range(3):
        np.add.at(vn, faces[:, k], fn)
    nr = np.linalg.norm(vn, axis=1, keepdims=True)
    nr[nr == 0] = 1
    vn_s = (vn / nr) @ M.T
    # F8: orient PER VERTEX toward the camera. The v1 global flip keyed on
    # mean(vn_z), which on a closed surface is ~1e-3 of the per-vertex scale,
    # i.e. numerical noise. (Measured immaterial for closed meshes; it is the
    # open-mesh case that made it worth removing.)
    vn_s = np.where((vn_s[:, 2] > 0)[:, None], -vn_s, vn_s)

    t_v = np.clip((scalars - vlim[0]) / (vlim[1] - vlim[0]), 0, 1)
    L = np.array(light_dir, float)
    L /= np.linalg.norm(L)
    ndl = np.clip(-(vn_s @ np.array([L[0], L[1], -abs(L[2])])), 0, 1)
    sh_v = ambient + diffuse * ndl
    rgb_v = cmap(t_v)[:, :3]

    img = np.ones((S, S, 3)) * np.array(bg, float)
    zb = np.full((S, S), np.inf)

    e1 = xy[faces[:, 1]] - xy[faces[:, 0]]
    e2 = xy[faces[:, 2]] - xy[faces[:, 0]]
    fnz = e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0]   # numpy>=2 has no 2-D cross
    for fi in np.where(np.abs(fnz) > 1e-12)[0]:
        i0, i1, i2 = faces[fi]
        x0, y0 = xy[i0]
        x1, y1 = xy[i1]
        x2, y2 = xy[i2]
        xmin = max(int(np.floor(min(x0, x1, x2))), 0)
        xmax = min(int(np.ceil(max(x0, x1, x2))), S - 1)
        ymin = max(int(np.floor(min(y0, y1, y2))), 0)
        ymax = min(int(np.ceil(max(y0, y1, y2))), S - 1)
        if xmin > xmax or ymin > ymax:
            continue
        den = (y1 - y2) * (x0 - x2) + (x2 - x1) * (y0 - y2)
        if abs(den) < 1e-12:
            continue
        PX, PY = np.meshgrid(np.arange(xmin, xmax + 1), np.arange(ymin, ymax + 1))
        w0 = ((y1 - y2) * (PX - x2) + (x2 - x1) * (PY - y2)) / den
        w1 = ((y2 - y0) * (PX - x2) + (x0 - x2) * (PY - y2)) / den
        w2 = 1 - w0 - w1
        m = (w0 >= -1e-9) & (w1 >= -1e-9) & (w2 >= -1e-9)
        if not m.any():
            continue
        zz = w0 * z[i0] + w1 * z[i1] + w2 * z[i2]
        sl = (slice(ymin, ymax + 1), slice(xmin, xmax + 1))
        hit = m & (zz < zb[sl])
        if not hit.any():
            continue
        col = (w0[..., None] * rgb_v[i0] + w1[..., None] * rgb_v[i1]
               + w2[..., None] * rgb_v[i2])
        sh = (w0 * sh_v[i0] + w1 * sh_v[i1] + w2 * sh_v[i2])[..., None]
        img[sl][hit] = np.clip(col * sh, 0, 1)[hit]
        zb[sl][hit] = zz[hit]
    return np.flipud(img.reshape(size, ss, size, ss, 3).mean(axis=(1, 3)))


def plotly_colorscale(cmap, n=33):
    """matplotlib colormap -> plotly colorscale, sampled t = 0 .. 1 in order.

    Built from the SAME cmap object render() uses, so the orientation that
    --selftest asserts (warm = negative on diverging maps, V_min darkest on
    sequential ones) carries over instead of being re-derived for plotly.
    """
    out = []
    for t in np.linspace(0.0, 1.0, n):
        r, g, b = (int(round(255 * c)) for c in cmap(float(t))[:3])
        out.append([float(t), f"rgb({r},{g},{b})"])
    return out


# covalent radii (A) for drawing bonds in the 3D view; TESTED_ELEMENTS only
_RCOV = {"H": .31, "B": .84, "C": .76, "N": .71, "O": .66, "F": .57, "Si": 1.11,
         "P": 1.07, "S": 1.05, "Cl": 1.02, "Br": 1.20, "I": 1.39, "Se": 1.20}


_ATOM_RGB = {"H": "#f2f2f2", "C": "#555555", "N": "#3050f8", "O": "#ff0d0d",
             "F": "#90e050", "Cl": "#1ff01f", "Br": "#a62929", "I": "#940094",
             "S": "#d9c21f", "P": "#ff8000"}


def esp_figure(verts, faces, V, symbols, coords, cmap, vlim, title="",
               kind="diverging"):
    """Interactive 3D surface (plotly): rotate, zoom, hover to read V.

    verts and coords in BOHR (as computed); shown in Angstrom. Lighting has
    no specular term for the same reason render() has none: a white
    highlight at an arbitrary place reads as a potential extremum. The
    surface starts opaque so its colours are exact; a button makes it
    see-through to show which atom a feature sits on.
    """
    import plotly.graph_objects as go
    P, X = np.asarray(verts) * BOHR, np.asarray(coords) * BOHR
    surf = go.Mesh3d(
        x=P[:, 0], y=P[:, 1], z=P[:, 2],
        i=faces[:, 0], j=faces[:, 1], k=faces[:, 2],
        intensity=V, intensitymode="vertex",
        colorscale=plotly_colorscale(cmap), cmin=vlim[0], cmax=vlim[1],
        colorbar=dict(title="V (kcal/mol)<br>" + scale_caption(kind), len=0.75),
        lighting=dict(ambient=0.62, diffuse=0.38, specular=0.0,
                      roughness=1.0, fresnel=0.0),
        hovertemplate="V = %{intensity:+.1f} kcal/mol<extra></extra>",
        name="ESP surface", opacity=1.0)
    bx, by, bz = [], [], []
    for a in range(len(symbols)):
        for b in range(a + 1, len(symbols)):
            cut = 1.15 * (_RCOV.get(symbols[a], .8) + _RCOV.get(symbols[b], .8))
            if np.linalg.norm(X[a] - X[b]) < cut:
                for u in (X[a], X[b]):
                    bx.append(u[0]); by.append(u[1]); bz.append(u[2])
                bx.append(None); by.append(None); bz.append(None)
    bonds = go.Scatter3d(x=bx, y=by, z=bz, mode="lines", hoverinfo="skip",
                         line=dict(color="#444444", width=5), name="bonds")
    atoms = go.Scatter3d(
        x=X[:, 0], y=X[:, 1], z=X[:, 2], mode="markers", name="atoms",
        text=symbols, hovertemplate="%{text}<extra></extra>",
        marker=dict(size=[3 if s == "H" else 5 for s in symbols],
                    color=[_ATOM_RGB.get(s, "#ff1493") for s in symbols],
                    line=dict(color="#222222", width=1)))
    fig = go.Figure([surf, bonds, atoms])
    fig.update_layout(
        title=title, showlegend=False, margin=dict(l=0, r=0, t=40, b=0),
        scene=dict(aspectmode="data", xaxis_visible=False,
                   yaxis_visible=False, zaxis_visible=False),
        updatemenus=[dict(type="buttons", direction="right", x=0.0, y=1.0,
                          xanchor="left", yanchor="top", buttons=[
            dict(label="opaque", method="restyle", args=[{"opacity": 1.0}, [0]]),
            dict(label="see-through", method="restyle",
                 args=[{"opacity": 0.45}, [0]])])])
    return fig

"""Helix crossing points of generated muons at fixed transverse radii (uniform B = 3.8 T along +z).

crossing(x0, y0, z0, pt, eta, phi, q, r) -> x, y, z at transverse radius r (cm), NaN when the helix
does not reach r going outwards from the vertex. Arrays broadcast; pt in GeV, lengths in cm.
A positive charge turns clockwise seen from +z (dphi/ds = -q / R, R = pt / (0.3 B)).
"""
import numpy as np

B = 3.8
RCM = 100.0 / (0.3 * B)   # radius of curvature in cm per GeV of pt


def crossing(x0, y0, z0, pt, eta, phi, q, r, iters=8):
    R = RCM * pt
    w = -q / R
    # straight-line start
    b = x0 * np.cos(phi) + y0 * np.sin(phi)
    c = x0 ** 2 + y0 ** 2 - r ** 2
    s = -b + np.sqrt(np.maximum(b * b - c, 0))
    for _ in range(iters):
        ph = phi + w * s
        x = x0 + (np.sin(ph) - np.sin(phi)) / w
        y = y0 - (np.cos(ph) - np.cos(phi)) / w
        f = x * x + y * y - r * r
        df = 2 * (x * np.cos(ph) + y * np.sin(ph))
        s = s - f / np.where(np.abs(df) > 1e-9, df, 1e-9)
    ph = phi + w * s
    x = x0 + (np.sin(ph) - np.sin(phi)) / w
    y = y0 - (np.cos(ph) - np.cos(phi)) / w
    z = z0 + s * np.sinh(eta)
    bad = (s < 0) | (np.abs(np.hypot(x, y) - r) > 1e-3) | (r < np.hypot(x0, y0))
    return np.where(bad, np.nan, x), np.where(bad, np.nan, y), np.where(bad, np.nan, z)


def separation(v, m1, m2, r):
    """v = (x0, y0, z0); m = (pt, eta, phi, q). Returns (d_rphi, d_z) at radius r in cm."""
    x1, y1, z1 = crossing(*v, *m1, r)
    x2, y2, z2 = crossing(*v, *m2, r)
    return np.hypot(x1 - x2, y1 - y2), np.abs(z1 - z2)

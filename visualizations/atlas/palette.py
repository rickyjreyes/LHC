"""One palette for renders and vector layers. sRGB, 0 to 1."""
import numpy as np

HEX = dict(
    page="#12181d", ink="#eef0ec", muted="#a9b2b5", faint="#5d696f", hair="#36424a",
    ivory="#ece4d2", glass="#8fc3e8", brass="#d9a13b", red="#d4513b", teal="#3f9f93",
    violet="#9d86e6", trough="#3f78b5", neutral="#b9b6ad",
)
RGB = {k: tuple(int(v[i:i + 2], 16) / 255 for i in (1, 3, 5)) for k, v in HEX.items()}


def linear(c):
    c = np.asarray(c, float)
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def diverge(v, limit=1.0):
    """Trough blue to neutral to brass. v is clipped at +-limit for colour only."""
    v = np.clip(np.asarray(v, float) / limit, -1, 1)[..., None]
    a, n, b = (np.array(RGB[k]) for k in ("trough", "neutral", "brass"))
    return np.where(v < 0, n + (a - n) * -v, n + (b - n) * v)

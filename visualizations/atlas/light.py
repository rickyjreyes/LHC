"""Additive light. One thread per event, summed, then exposed like film.

Coordinates are inches from the lower left corner of the page. Each colour has
its own exposure plate, so the order of drawing does not matter.
"""
import numpy as np

from .palette import RGB


class Light:
    def __init__(self, w, h, dpi):
        self.w, self.h, self.dpi = w, h, dpi
        self.nx, self.ny = round(w * dpi), round(h * dpi)
        self.unit = dpi / 240            # a thread is 1/240 inch wide at any resolution
        self.plates = {}

    def plate(self, colour):
        if colour not in self.plates:
            self.plates[colour] = np.zeros((self.ny, self.nx))
        return self.plates[colour]

    def rows(self, y0, y1):
        """Pixel rows between two heights and their heights, top to bottom."""
        a, b = sorted((round((self.h - y0) * self.dpi), round((self.h - y1) * self.dpi)))
        j = np.arange(max(a, 0), min(b, self.ny))
        return j, self.h - (j + 0.5) / self.dpi

    def threads(self, colour, path, y0, y1, w):
        """Steep threads. path(y) gives the x of every thread at height y."""
        p = self.plate(colour)
        w = np.broadcast_to(np.asarray(w, float) * self.unit, np.shape(path(y0)))
        for j, y in zip(*self.rows(y0, y1)):
            x = path(y) * self.dpi - 0.5
            i = np.floor(x).astype(int)
            f = x - i
            ok = (i >= 0) & (i < self.nx - 1)
            i, f, v = i[ok], f[ok], w[ok]
            p[j] += np.bincount(i, v * (1 - f), self.nx) + np.bincount(i + 1, v * f, self.nx)

    def strokes(self, colour, X, Y, w):
        """Polylines of any direction, one per row of X and Y."""
        X, Y = np.atleast_2d(X) * self.dpi - 0.5, (self.h - np.atleast_2d(Y)) * self.dpi - 0.5
        w = np.broadcast_to(np.asarray(w, float), len(X)) * self.unit
        p = self.plate(colour).ravel()
        for a in range(0, len(X), 4000):
            x, y, v = X[a:a + 4000], Y[a:a + 4000], w[a:a + 4000]
            for s in range(x.shape[1] - 1):
                dx, dy = x[:, s + 1] - x[:, s], y[:, s + 1] - y[:, s]
                n = max(int(np.ceil(np.hypot(dx, dy).max())), 1)
                t = (np.arange(n) + 0.5) / n
                self._splat(p, (x[:, s, None] + dx[:, None] * t).ravel(), (y[:, s, None] + dy[:, None] * t).ravel(),
                            np.repeat(v * np.hypot(dx, dy) / n, n))

    def _splat(self, p, x, y, v):
        i, j = np.floor(x).astype(int), np.floor(y).astype(int)
        ok = (i >= 0) & (j >= 0) & (i < self.nx - 1) & (j < self.ny - 1)
        i, j, x, y, v = i[ok], j[ok], x[ok], y[ok], v[ok]
        f, g = x - i, y - j
        k = j * self.nx + i
        if not len(k):
            return
        lo = k.min()
        for o, u in ((0, (1 - f) * (1 - g)), (1, f * (1 - g)), (self.nx, (1 - f) * g), (self.nx + 1, f * g)):
            c = np.bincount(k + o - lo, v * u)
            p[lo:lo + len(c)] += c

    def wash(self, colour, x0, x1, y0, y1, w):
        """Flat light over a rectangle."""
        j, _ = self.rows(y0, y1)
        self.plate(colour)[j[0]:j[-1] + 1, round(x0 * self.dpi):round(x1 * self.dpi)] += w

    def exposed(self):
        """Film response. Dense light turns from its own colour towards ivory."""
        out = np.empty((self.ny, self.nx, 3))
        out[:] = RGB["page"]
        pale = np.array(RGB["ivory"])
        for c in sorted(self.plates):
            e = self.plates[c][..., None]
            hot = np.clip((e - 1.6) / 6, 0, 1) ** 1.2 * 0.8
            col = np.array(RGB[c]) * (1 - hot) + pale * hot
            out = 1 - (1 - out) * (1 - col * (1 - np.exp(-e)))
        return (np.clip(out, 0, 1) * 255 + 0.5).astype(np.uint8)

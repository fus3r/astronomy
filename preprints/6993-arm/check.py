"""Check the signed and positive detector inequalities on the archived integer data.

The checker needs NumPy and gmpy2. Its inequalities use integers throughout.
"""

from pathlib import Path
from fractions import Fraction
from hashlib import sha256
import sys
import numpy as np
from gmpy2 import mpz

P = 10**10
W = 10**8
M = 10**8
Y = 10**6
N = 400
WIDTH = 2 * N + 1
K = 344
TOTAL = WIDTH + 2 * K
CELL = 4512


def check(ok, meaning):
    if not ok:
        raise ValueError(meaning)


def rectangle_mask():
    # Coordinates in milliarcseconds. The grid origin is (0,−10).
    i = np.arange(-N, N + 1) * 25
    j = i - 10
    x, y = np.meshgrid(i, j)
    # Include every vertex belonging to any cell touching the closed 9 arcsec disk.
    reach = np.maximum(abs(x) - 25, 0) ** 2 + np.maximum(abs(y) - 25, 0) ** 2 <= 9000**2
    # Cell indicators indexed by their lower-left vertex. Reflection interchanges
    # the north and south edges. Round to the outside of the comparison strip.
    c = (x >= 3800) & (x < 8500) & (y >= -360) & (y < 240)
    h = 830 - y - 25
    d = 830 - 2 * h
    side = (
        (h >= -360)
        & (h < 240)
        & (100 * (x + 25) > 380000 - 42 * d)
        & (100 * x < 850000 + 2 * d)
    )
    check(
        c.sum() == CELL and side.sum() == 4947 and not np.any(c & side),
        "aperture widths",
    )
    return c.astype(np.int64), side.astype(np.int64), reach


def smooth(cells, blur):
    # The density is constant within each offset cell. At a grid corner its
    # integral against the aperture mask is a sum of whole cell probabilities.
    support = np.argwhere(cells != 0)
    y, x = support.T
    out = np.zeros_like(cells)
    for j, i in np.ndindex(blur.shape):
        out[y + j - 7, x + i - 7] += cells[y, x] * int(blur[j, i])
    return out


def footprint(data, filters=3):
    spans = data["span"].astype(np.int64)
    coeff = data["coefficient"].astype(np.int64)
    pixels = data["sample"].astype(np.int64).cumsum()
    weights = data["weights"].astype(np.int64)
    image = data["flux"].astype(np.int64)
    n = len(image)
    check(n == 327745 and spans.shape == (n,) and weights.shape == (filters, n), "coadd size")
    check(
        spans.min() > 0
        and spans.max() <= 9
        and spans.sum() == len(coeff) == len(pixels),
        "sparse format",
    )
    check(pixels.min() >= 0 and pixels.max() < WIDTH**2, "node addresses")
    check(np.bincount(pixels).max() <= 5, "footprint multiplicity")
    check(coeff.min() >= 0 and coeff.max() <= M, "interpolation factors")
    check(np.all(np.add.reduceat(coeff, spans.cumsum() - spans) == M), "column sums")
    check(
        weights.min() >= -4 * W and weights.max() <= 4 * W and weights[1].max() <= 0,
        "detector weights",
    )
    # Each pixel addresses at most 9 nodes and each node at most 5 pixels.
    # Maximum absolute intermediate ≤ 5*4*W*M < 2^63.
    grid = []
    for w in weights:
        g = np.zeros(WIDTH**2, dtype=np.int64)
        np.add.at(g, pixels, coeff * np.repeat(w, spans))
        g = -np.floor_divide(-g, M)
        check(g.min() >= -3 * W and g.max() <= 3 * W, "footprint bounds")
        grid.append(g.reshape(WIDTH, WIDTH))
    return grid, weights, image


def packed(a):
    # Map index (row,col) to the digit row*TOTAL+col of an integer in base 2^64.
    z = np.zeros((len(a), TOTAL), dtype="<u8")
    z[:, : len(a)] = a
    return mpz.from_bytes(z.tobytes(), "little")


def convolution(a, p):
    # Add 3 to the signed footprint before multiplying. The highest possible
    # digit is 6*W*P = 6e18 < 2^63, so no digit carries to the next position.
    # The highest output column is TOTAL-1, so columns cannot wrap.
    number = packed(a + 3 * W) * packed(p)
    buf = number.to_bytes(8 * TOTAL * TOTAL, "little")
    z = np.frombuffer(buf, dtype="<i8").reshape(TOTAL, TOTAL)
    # Undo the added offset using exact rectangular sums of the point response.
    f = np.pad(p, ((1, 0), (1, 0))).cumsum(0).cumsum(1)
    hi = np.minimum(np.arange(TOTAL) + 1, len(p))
    lo = np.maximum(np.arange(TOTAL) + 1 - WIDTH, 0)
    mass = (
        f[hi[:, None], hi]
        - f[lo[:, None], hi]
        - f[hi[:, None], lo]
        + f[lo[:, None], lo]
    )
    return z - (3 * W) * mass


def shifted(node, axis, side, scale):
    # Integer interpolation at a knot, or one scale subdivision to either side.
    if side == 0:
        return scale * node
    return (scale - 1) * node + np.roll(node, -side, axis=axis)


def drift(response, goal, reach, scale=25):
    # Clip the exterior to zero. No value inside the disk changes. Round up
    # to units of 1/P before interpolation. Absolute numerators stay below
    # 4*100**2*P. Both grids have a wide zero collar around the test region.
    check(scale in (25,100), "subdivisions of a 25 mas cell")
    a = np.where(reach, -np.floor_divide(-response, W), 0)
    check(np.max(abs(a)) <= 3 * P, "vertex bound")
    pairs = [(0, 0), (-1, 0), (1, 0), (0, -1), (0, 1)]
    for i, p in pairs:
        left = shifted(a, 0, i, scale)
        right = shifted(goal, 0, p, scale)
        for j, q in pairs:
            check(
                np.all(shifted(left, 1, j, scale) <= shifted(right, 1, q, scale)),
                "vertex inequality under displacement",
            )


def linear(w, image):
    # Python integers for the final sums.
    return sum(int(a) * int(b) for a, b in zip(w, image, strict=True)), sum(map(int, w))


def run(path):
    print("archive", sha256(path.read_bytes()).hexdigest(), flush=True)
    with np.load(path, allow_pickle=False) as data:
        grid, weights, image = footprint(data)
        psfs = data["optics"].astype(np.int64)
        k = data["blur"].astype(np.int64)
    check(k.shape == (16, 16) and k.min() >= 0 and k.sum() == P, "compact kernel")
    check(
        np.array_equal(k, k[::-1]) and np.array_equal(k, k[:, ::-1]), "symmetric kernel"
    )
    check(
        psfs.shape == (2, 2 * K + 1, 2 * K + 1)
        and psfs.min() >= 0
        and np.all(psfs.sum(axis=(1, 2)) == P),
        "point responses",
    )
    c, l, reach = rectangle_mask()
    inside = np.pad(reach, K)
    signed = smooth(c - l, k)
    targets = [signed, -smooth(c, k), signed]
    outer = 0
    for n, (a, g) in enumerate(zip(grid, targets, strict=True)):
        check(np.count_nonzero(g[~reach]) == 0 and np.abs(g).max() <= P, "support")
        goal = np.pad(g * W, K)
        for label, p in zip(["all", "solar"], psfs, strict=True):
            response = convolution(a, p)
            if n == 2:
                drift(response[K : K + WIDTH, K : K + WIDTH], g, reach)
            excess = response - goal
            maximum = int(excess[inside].max())
            outside = excess[~inside]
            peak = int(outside.max())
            mass = sum(map(int, outside[outside > 0]))
            print(
                ["comparison", "negative upper", "one mas"][n],
                label,
                "maximum interior residual",
                maximum,
                "exterior peak",
                peak,
                "exterior positive sum",
                mass,
                flush=True,
            )
            check(maximum <= 0, "optical inequality")
            if n == 1:
                check(peak <= 0, "outside upper")
            else:
                outer = max(outer, peak)
    print(
        "exterior response per unit of surface-brightness weight <=",
        Fraction(outer, P * W),
    )
    terms = [linear(w, image) for w in weights]
    print("integer flux products and detector weight sums", terms)
    for sky in (0, 42000, 73370, 100000, 117140, 150000, 170000, 192307):
        d, u, f = (Fraction(v - sky * a, W * Y * CELL) for v, a in terms)
        check(u < 0, "positive denominator")
        if sky == 100000:
            check(
                d > Fraction(12, 1000) and -d / u > Fraction(86, 1000),
                "reported nominal thresholds",
            )
        print(
            "sky",
            sky,
            "signed",
            d,
            "upper",
            -u,
            "ratio",
            round(float(-d / u), 6),
            "drift",
            f,
            "drift ratio",
            round(float(-f / u), 6),
        )
    print("PASS")


if __name__ == "__main__":
    run(
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).parent / "data" / "measurement.npz"
    )

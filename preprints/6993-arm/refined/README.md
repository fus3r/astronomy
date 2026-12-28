# The 24-strip comparison

[Manuscript](../paper.pdf) · [Earlier row comparison](../paired/README.md) · [Trajectory derivation](../orbit/README.md) · [Geometric implications in Lean](../../../lean/Sector.lean)

The [earlier comparison](../paired/README.md) lets two rows share the cost of matching the light at each point in the central row. The original calculation included ellipse shapes that gave the limb of a shell considerable freedom. The revised comparison uses additional inequalities from the same orbit and checks the **final** weights with outward rounding. Both designs used information from the observed image.

## Reproduce the numerical results

Use a writable copy of this directory and the Python environment described [one level up](../README.md). These commands assume a C++17 compiler and binary64 arithmetic with rounding to nearest, gradual underflow and correctly rounded basic operations and square root. Leave floating-point contraction off.

```sh
c++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -DPAIRED -I../orbit across.cpp -o across
./across ../orbit/spline.txt 1 0 25 boxes.csv > local.csv
diff -u main.csv local.csv

c++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math sector.cpp -o sector
./sector input.txt .0002 2500000 61 > local-bounds.csv
diff -u fine.csv local-bounds.csv

python3 pattern.py > pattern.txt
c++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math round.cpp -o round
./round < pattern.txt > local-rounded.csv
diff -u round.csv local-rounded.csv
```

The first calculation checks orbit boxes. The second estimates losses from the sampled design. The third checks the corrected design directly. The recorded files give a reference build. Compiler differences can affect subdivisions. Investigate any unresolved region or positive deficit before using a modified result.

## Tightening the geometric approximation

Use the [original notation and bounds](../orbit/README.md). The common reference plane uses a disk of radius 4.5 arcsec centered at $(5.03,0)$. A given transverse velocity slice uses an affine reference within 0.10 arcsec of the center. For the refined calculation [across.cpp](across.cpp) and [universal.hpp](universal.hpp) check the following stronger estimates.

* The line-of-sight coordinate is $Z\ge1.83$, the angular slope $|z_\perp|/Z\le0.05$ and the smaller transverse singular value at the reference is at least 0.798.
* The norm of the line-of-sight row of the retarded Cartesian velocity derivative restricted to the transverse plane is at most 0.543 at the reference.
* The [summary](main.csv) records 14,938 accepted boxes, 799 exclusions and no unresolved boxes in the prescribed domain. [Independent evaluations](stress.csv) compare the expansions with direct solutions and a separate numerical integrator. These tests use the same physical approximations.

The original local bound gives $h\le0.000057$ au for any relevant segment length. The Cartesian second derivative has norm below 1. Thus the longitudinal derivative along such a segment is bounded in absolute value by 0.544. Using $Z_1\le1.58$, $M_t\le29.063$ and $N\le0.45110$ gives

$$
t_1\le(0.544+0.05\times1.58)/c<0.00361,\qquad
Z_2<0.662,\qquad P<1.023 .
$$

The second derivative after projection has norm bounded by $1.023(0.662+2\times0.544\times1.58/1.83)<1.64$. Hence the linearization error satisfies $e\le0.82h^2$. The new singular value bound gives $0.798h\le4.60/S+e$. This implies $h\le0.0000523$ au and $Se<0.00025$ arcsec. [Sector.localization](../../../lean/Sector.lean) checks the scalar argument. The orbit enclosures still rely on the numerical error allowances in the [Taylor arithmetic](../orbit/patch.hpp).

## Three parameter boxes

Before the common displacement, the ellipse parameters satisfy all the original paired bounds. We further check the union of two regions in [across.cpp](across.cpp). The broad one has $0.030d-0.045\le qb\le0.130d+0.055$. The narrow one requires $d\ge-0.010$, $p\in[-0.0004,0.0001]$, $q\in[0.999,1.003]$ and $0.10d-0.015\le qb\le\min(0.30d+1.26,0.50d+0.36)$.

Write $U=x+d-d_x+p(y-d_y)$. With $|d_x|,|d_y|\le0.25$ the difference $|U-x-d|$ is below 0.263. Put $v=1/(U+4-x)$. For the narrow case we use the first upper bound at small $v$ and the second at larger $v$. The following three boxes cover all possibilities, with lower and upper limits $md+c\le qb\le Md+C$.

| Region | $v$ | $m$ | $M$ | $c$ | $C$ |
| --- | --- | ---: | ---: | ---: | ---: |
| Narrow | $[0,0.122]$ | 0.10 | 0.30 | −0.015 | 1.26 |
| Narrow | $[0.122,0.269]$ | 0.10 | 0.50 | −0.015 | 0.36 |
| Broad | $[0,0.310]$ | 0.030 | 0.130 | −0.045 | 0.055 |

Use $s\in[0,1]$ to interpolate between the displaced lower and upper limits. For both $a=1.13$ and $a=-1.12$ the same $s$ works. Write $L=c-4.263m$, $H=C-3.737M$. Then

$$
\frac{q(b-d_y)+qa/2}{U}
=\frac{m+(M-m)s+v\left[L+(H-L)s+q(a/2-0.25+0.5s)\right]}{1+(x-4)v}.
$$

[Sector.coordinates](../../../lean/Sector.lean) proves this covering statement. The [row formulas and derivatives](../paired/README.md) now apply with this expression as $t_a$ and $1/U=v/(1+(x-4)v)$.

## A direct check of the final comparison

Each of 24 lines of [input.txt](input.txt) encodes one 0.025 arcsec slab. The first five fields are the row index, the two positive offset magnitudes and the two edges. Three 43-knot linear splines follow. [sector.cpp](sector.cpp) supplies the [loss estimate](fine.csv) for each active interval. The reference builder [in paired.py](../paired.py) lowers both incident central knots by at least the estimated loss plus 0.000020. It rounds central values downward and side values upward at a scale of $10^7$. The original positive central window, rounded upward, defines the denominator.

[pattern.py](pattern.py) extracts these signed integer knots. [round.cpp](round.cpp) checks the resulting deficit on all three boxes with intervals rounded outwards after each operation. On a given box it first tries the direct interval bound and then a midpoint bound using all intervening slopes. When a partial derivative has strict sign throughout, checking the maximizing face suffices. Otherwise the program bisects. For a transfer with $0<\rho\le1/32$, we have $U\ge x-0.775$ and

$$x_a=x-p\Delta_a-(1-\rho)U\le0.775+(8.6-0.775)/32+0.020\times1.85<1.2.$$

Both side splines vanish there. The code includes zero among the slopes when an interval crosses that cutoff. A central piece with both endpoints nonpositive already satisfies the signed inequality.

The [reference run](round.csv) examined 741 active intervals, visited 5,966,381 boxes and reached depth 56. Every final upper bound was negative. The calculation checks the exact knots used in the response test. Its validity is conditional on the implementation and floating-point environment. The algebra and integral implications have separate Lean proofs. Neither calculation certifies the telescope model or the observed counts.

# Can the two side rows account for an entire row on the arm?

[Paper](../paper.pdf) · [Weights](input.txt) · [Subdivisions](fine.csv) · [Conditional integral proof](../../../lean/Paired.lean) · [Detector check](../paired.py)

All coordinates here are in arcseconds. The test emerged after inspecting the asteroid image. Its usefulness depends on putting negative weight where the competing model must put light. We require this for hollow shells, for which the brightness can **increase** with distance from the center.

## What must be checked

Fix an ellipse with squared radius

$$r^2=U^2+q(y+b-d_y)^2,\qquad U=x+d-d_x+p(y-d_y).$$

Use the [orbital inequalities](../orbit/README.md), $|d_x|, |d_y|\le 0.25$, $2.4\le x\le8.6$, and $-0.36\le y\le0.24$. The displacement combines a 0.05 registration allowance with a compact kernel of half-width 0.20. It is common to a component when applying the integral inequality. One additional milliarcsecond of individual motion is handled at the detector.

For each choice $a=1.13,-1.12$, let $y_a=a-y$ and $\Delta=a-2y$. Move along the same ellipse to the new row. The positive branch has

$$U_a^2=U^2-\Delta q(2b-2d_y+a),\qquad x_a=x-p\Delta+U_a-U.$$

There is no contribution if the right-hand side for $U_a^2$ is nonpositive. Otherwise the horizontal change of variable is increasing with Jacobian $U/U_a$. Write $G_+$ and $G_-$ for the two nonnegative side weights. A sufficient condition for the central weight $C$ is

$$ C(x)\le \sum_{a}\mathbf 1_{U_a^2>0}\frac{U}{U_a}G_a(x_a). $$

Multiplying by any nonnegative measurable profile of $r^2$ and integrating in $x$ gives an upper bound by the two **full** weighted side rows. Each change of variable is used once per side. The $y$ reflections have absolute Jacobian one. Integrating over the central rows and then over shapes, times, speeds and common displacements preserves the inequality. The theorems `row`, `strip` and `mixture` check this implication in Lean. In particular no monotonicity of the radial profile is assumed.

## A bounded region for the calculation

The shape parameters $d,b$ need no separate upper limits. Since $U\ge x+d-0.263\ge x-0.763>0$, set $H=1/U=v/(x-0.763)$ with $0\le v\le1$. The quantity $q(b-d_y)$ is between $-0.30q$ and $1.30+0.410(U-x+0.263)-0.415q$. Interpolate this interval by a second coordinate $0\le s\le1$. Then

$$
\begin{aligned}
t_a&=\frac{q(b-d_y)+qa/2}{U}\\
&=0.410s(1-v)+H\big[q(a/2-0.30-0.115s)+1.095s\big],\\
E&=\Delta t_a,\qquad \rho=\sqrt{1-2HE},\\
A&=1/\rho,\quad V=2E/(1+\rho),\quad x_a=x-p\Delta-V .
\end{aligned}
$$

The same $s,v$ apply to both sides. Taking their full unit square can include additional shapes. The formulas extend to $v=0$. Lean checks `coordinates` and `normalized`. The calculation uses $-0.020\le p\le0.001$ and $0.995\le q\le1.615$.

At $0<\rho\le0.03$, $x_a=x-p\Delta-(1-\rho)U\le0.763+0.03(8.6-0.763)+0.04<1.04$. All side weights vanish through $x=1.2$. The inactive branch therefore joins an interval where the side contribution is already zero.

## Computing and correcting the worst deficit

The eight rows of [input.txt](input.txt) begin with a zero-based row number, 1.13, 1.12 and lower and upper $y$ edges. Each is followed by 43 central, 43 positive-side and 43 negative-side weights at $x=1.0,1.2,\ldots,9.4$. Interpolate linearly, extending by zero. The $y$ slabs are 0.075 wide. Choose either adjacent formula on a shared edge. The original weights came from a linear program with sampled constraints. **Those weights alone fail the inequality.**

[paircheck.cpp](paircheck.cpp) bounds the original deficit $C-\sum A G_a(x_a)$ on each active $x$ interval and $y$ slab, varying $x,y,p,q,v,s$ together. Two upper bounds are available on a box. The first subtracts lower enclosures for each side from the maximum central value. The second uses the value at the midpoint and an enclosure of the gradient times the coordinate half-widths. For $G=G_a(x_a)$ with local slope $m$ the derivatives of $A G$ through $E,H$, holding the other variable and $x-p\Delta$ fixed, are

$$
\partial_E(AG)=A^2(-m+GHA),\qquad
\partial_H(AG)=A^2(-mV^2/2+GEA).
$$

We include all slopes met across a knot and zero at an inactive branch. The code restricts a coordinate to the maximizing face if its derivative has strict sign throughout the box. Otherwise it bisects. A depth or evaluation limit records the available upper bound even if it is loose. The numerical work uses binary64 with guards on knot, square-root and sign tests and an additional $10^{-7}$ in each recorded bound. These guards have no formal rounding proof.

For each active interval, charge its [bound](fine.csv) plus $0.000020$ to both endpoints of the central weight. At each knot keep the largest charge from incident intervals. Interpolation subtracts at least the required amount throughout the interval. Use the positive part of the corrected function for the theorem since the sides are nonnegative. The detector may use the smaller signed function directly. The denominator uses the original positive central weight. The correction removes about 0.83% of the original central integral. The [stress tests](../data/checkpoints.csv) compare direct evaluations with the recorded bounds before the additional charge.

## Replay

From this directory with a standard C++17 compiler, in a writable copy, run

```sh
c++ -std=c++17 -O3 -ffp-contract=off paircheck.cpp -o paircheck
./paircheck input.txt 0.0002 2500000 61 > local.csv
diff -u fine.csv local.csv
```

The three arguments after the filename set the target gap, the evaluation limit per active interval and maximum depth. There are 248 intervals with a total of 4,921,060 box evaluations on the reference build. Floating-point details can affect subdivisions. Investigate any newly larger upper bound before using the distributed detector weights. [paired.py](../paired.py) reads the recorded bounds to reconstruct those corrected target responses. No compiler is needed to check the detector arithmetic alone.

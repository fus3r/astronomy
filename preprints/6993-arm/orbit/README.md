# From the solar orbit to the ellipse family

[Paper](../paper.pdf) · [Launch table](spline.txt) · [Code](across.cpp) · [Paired result](paired.csv) · [Weight calculation](../paired/README.md)

A grid of simulated ejection times leaves gaps where a short burst could occur. We subdivide the continuous ranges of age, pressure ratio and velocity along one axis. A local approximation handles the two remaining velocity components. The numerical enclosure uses binary64 and explicit residual estimates. Lean checks the consequences of the local error bounds and a separate integral inequality. It does not check the orbital calculation, ephemeris or force law.

## Running the calculation

From a writable copy of this directory run

```sh
c++ -std=c++17 -O3 -ffp-contract=off -DPAIRED across.cpp -o paired
./paired spline.txt 1 0 25 boxes.csv > local.csv
diff -u paired.csv local.csv
```

The program reads all 316 cubic pieces. The optional parameters after the file are the stride, zero-based offset, maximum depth and path for a subdivision log. The `total` row reports total age span, parameter volume, excluded volume, calls, passes, exclusions, unresolved boxes and maximum depth. An unresolved box gives a nonzero exit. The reference build completes with **6,754 passes, 799 exclusions and no unresolved boxes**. Floating-point details can affect individual subdivisions and margins.

Omit `-DPAIRED` to reproduce [main.csv](main.csv) for the earlier, single-side inequality. That run covers a smaller disk of radius 3.2 at $(5.85,0.40)$ with a minimum singular value of 0.68. It has 6,751 passes and 801 exclusions. The paper uses the larger disk below.

## The physical approximation

Let $T$ be age in days, $0.1\le T\le315$, and let $\beta\in[0,0.35]$ be the ratio of radiation pressure to solar gravity. Use Cartesian coordinates in au and days. Interpolate the parent state $(r_0,v_0)$ at the release epoch from the daily JPL table using cubic Hermite splines. Propagate a parent with solar gravitational parameter $\mu=0.0002959122082855911$ and a grain with parameter $(1-\beta)\mu$ from that same point. Use a constant offset from the parent velocity at release, representing the grain **after** escape. The grain obeys

$$
r''(t)=-(1-\beta)\mu\,r(t)/|r(t)|^3.
$$

At the observation, write the vector from the observer to the grain as $z=D\ell+r(t)-r_{\rm parent}(T)$, where $\ell$ is the observed unit direction toward the parent and $D=1.86882609272634$ au. Solve $t=T-(|z|-D)/c$, with $c=173.1446327$ au/day. Let $Z=\ell\cdot z$, and let $z_\perp$ be the other two components in the rotated sky frame. Use a tangent plane,

$$ F = D z_\perp/Z,\qquad S=(180/\pi)\,3600/D=110371.32\ \text{arcsec/au}. $$

The reported position is $SF$. The orientation uses position angle $74.412^\circ$ east of north along $+x$ and $164.412^\circ$ along $+y$. The observer and parent direction are fixed at the nominal epoch used to rotate the launch table. This is a differential two-body approximation. Planetary tides, the asteroid's gravity during escape, rotation, gas forces, fragmentation, grain charging and changing radiation efficiency can all change the result. Motion during the visit and the conversion from grain number to detected light are separate observational assumptions.

## A uniform curvature bound in velocity

Express a velocity perturbation by $a=T\,\delta v$ in au. In each application use an upper limit $U$ on the magnitude of the initial velocity offset in au/day throughout the line segments being differentiated. The code converts m/s with $86400/149597870700$.

**Distance and speed.** Take $R=2.7$ au, $V=0.013$ au/day. Write $r_0$ here for the initial radius, $v_r$ for the radial speed and $v_t$ for the transverse speed before the impulse. Check $r_0>R$ and $U<v_t$. Before a first crossing of $R$, conservation of energy gives the speed bound

$$
\sqrt{(|v_0|+U)^2+2\mu(1/R-1/r_0)} \le V.
$$

If $r_0-R>1.001TV$, no such crossing is possible through time $1.001T$. Otherwise require

$$
(|v_r|+U)^2+(1-r_0^2/R^2)(v_t-U)^2+2\mu(1/R-1/r_0)<0 .
$$

By angular momentum conservation this upper bounds the squared radial speed at a putative crossing. The transverse coefficient is negative, so its upper bound uses the **minimum** possible transverse speed. The tests cover the parent too. The emission-time map sends $[0.999T,1.001T]$ into itself because $(2.001)V/c<0.001$. Its Lipschitz constant is at most $V/c<1$.

**Fixed time.** Throughout this domain the norm of the force derivative is at most $k^2=2\mu/R^3$. Its second derivative twice in any unit direction is at most $6\mu/R^4$ in norm. For the latter, after scaling out $(1-\beta)\mu/|r|^4$, the squared norm equals $9-18u^2+45u^4\le36$, with $u$ the cosine to the radial direction.

Let subscripts $a$ denote differentiation along any unit direction in scaled velocity. Differentiate the integral equation for $r$. The first variation has initial conditions $(0,\delta/T)$ for a unit vector $\delta$, and the second variation starts at zero. Taking norms and iterating the nonnegative Volterra kernel $k^2(t-s)$ gives

$$
|r_a(t)|\le \frac{\sinh(kt)}{kT},\qquad
|r_{at}(t)|\le \frac{\cosh(kt)}{T}.
$$

For the second variation the forcing is bounded by $(6\mu/R^4)|r_a|^2$. The scalar Green function gives

$$
|r_{aa}(t)|\le\frac{6\mu}{R^4}\int_0^t
\frac{\sinh(k(t-s))}{k}\left(\frac{\sinh(ks)}{kT}\right)^2 ds
=\frac{(\cosh(kt)-1)^2}{Rk^2 T^2}.
$$

Apply $t\le1.001T$, $T\le315$ and, for the mixed derivative, $1/T\le10$. The positive power series make the endpoint bounds immediate. The three respective bounds $M,M_t,N$ can be taken as $1.57982,29.06244,0.45110$ with outward rounding. The calculation uses the expressions above before rounding.

**Emission time and projection.** With $\gamma=(1-V/c)^{-1}$ and $Z\ge1.7$, the total derivative bounds satisfy

$$
Z_1=\gamma M,\quad t_1=Z_1/c,\quad
Z_2=\gamma\left[N+2M_t t_1+\frac{\mu}{R^2}t_1^2
       +\frac Vc\frac{Z_1^2}{1.7}\right].
$$

Here $Z_1,Z_2$ bound derivatives of the full vector $z$, and $t_1$ bounds the time derivative with respect to $a$. The last term follows from $|(|z|)''|\le |z''|+|z'|^2/|z|$. For $\Pi(z)=Dz_\perp/Z$ the derivative norm is at most $P=D\sqrt{1+0.1^2}/1.7$ if $|z_\perp|/Z\le0.1$. Direct differentiation gives $\Pi''[h,h]=-2(\ell\cdot h)\Pi'[h]/Z$. Thus any second directional derivative of $F$ has norm bounded by

$$ H=P(Z_2+2Z_1^2/1.7)\simeq4.3290<4.5\ {\rm au}^{-1}. $$

## Scaled orbit

The launch table gives the cubic Hermite coefficients in Cartesian coordinates aligned with the two sky axes and the line of sight. Its 17-digit precision fixes the numerical model, including its rounding. Interpolate within each piece using the time difference between the piece's earlier epoch and the launch. The velocity is the derivative with respect to the forward time coordinate. Express lengths in au and use the nominal grain age $T$ in days as time unit. Write $\tau=t/T$, $x$ for initial position, $r=|x|$, $v$ for initial velocity multiplied by $T$ including the grain's kick, and $m=(1-\beta)\mu T^2$.

[universal.hpp](universal.hpp) uses a scalar variable $s$ with $ds/d\tau=1/|r_{\rm grain}|$. Set $h=x\cdot v$, $k=2m/r-v\cdot v$ and $B=m-rk$. Define

$$
F_i(s,k)=s^i\sum_{j\ge0}\frac{(-ks^2)^j}{(2j+i)!}.
$$

Then $\partial_sF_i=F_{i-1}$, $F_0=1-kF_2$ and $F_1=s-kF_3$. The scaled time, radius and displacement from the initial position are

$$
\tau(s)=rs+hF_2+BF_3,\quad R(s)=r+hF_1+BF_2,\quad
\Delta(s)=(\tau-mF_3)v-mF_2 x/r .
$$

For example, substituting $F_1^2=2F_2-kF_2^2$ and $F_1=s-kF_3$ gives $|x+\Delta|=R$. Differentiating with $d/d\tau=R^{-1}d/ds$ gives the initial velocity $v$ and acceleration $-m(x+\Delta)/R^3$. The radial and speed tests from the local bound above apply to the entire interval, including the parent. Subtract the parent's displacement at $\tau=1$ and add $D$ in the line-of-sight coordinate to get the observer-relative vector $z$. Its emission time obeys $\tau=1-(|z|-D)/(cT)$.

## Residuals and derivatives

The polynomial guesses $\hat s,\hat \tau$ can be inaccurate. Only the residual test is used to accept a box. Let $e_K$ bound $|\tau(\hat s)-\hat\tau|$, and $e_R$ bound $|(\hat\tau-1)+(|\hat z|-D)/(cT)|$, with both guesses substituted in the displacement formula. The two guessed times are checked to lie within $[0.999,1.001]$. At $\tau(\hat s)$ the displacement formula would differ from its guessed value by at most $VT e_K$ due to the velocity coefficient, where $V=0.013$ au/day. Evolution from that time to $\hat\tau$ contributes at most another $VT e_K$. Light time is a contraction with factor $V/c$. Thus

$$
|\tau-\hat\tau|\le (e_R+2Ve_K/c)/(1-V/c),\qquad
|s-\hat s|\le (e_K+|\tau-\hat\tau|)/2.7 .
$$

For the parent the second formula applies with exact time. The denominator uses the same lower distance bound in au. No convergence assumption about Newton iteration is needed.

At fixed time the scalar derivative in the three velocity coordinates is

$$
\nabla_v s=-[F_2x+(hF_{2,k}-rF_3+BF_{3,k})(-2v)]/R.
$$

Differentiate the displacement using $\nabla_v F_i=F_{i-1}\nabla_v s-2F_{i,k}v$. Multiply the resulting matrix on the left by $I-z' z^\top/(cT|z|+z\cdot z')$, with $z'$ the derivative in scaled time, to account for light time. Finally differentiate the tangent-plane projection. The code expresses derivative rows in projected au per scaled au, with positions in arcsec.

## A reference for every longitudinal velocity

Let $n$ be the unit cross product of the two derivative rows at zero kick. This fixes a single axis for each $(T,\beta)$ independently of the velocity subdivision. Its sign can differ from a cross product in the original basis. Both directions are covered. At each longitudinal velocity $w\in[-50,50]$ m/s, choose a polynomial prediction of a transverse reference kick and project it onto $n^\perp$. The initial prediction and two corrections have no status as bounds. **The final projected reference is checked afresh.** It may be virtual, outside the physical ball. The speed and radial checks include both the ball and the virtual velocity, hence the segments used in Taylor's theorem.

From the zero-kick position at its own emission time, every relevant position is within $1.6 T U+0.002 T V$ au, with $U$ the chosen kick bound in au/day. The doubled time allowance covers both emission times. This gives a sufficient exclusion by distance to the aperture disk before the reference calculation. The check is repeated for axial distance and projection slope including the virtual reference.

The [weights](../paired/input.txt) are supported in $[1.2,8.8]\times[-1.36,1.49]$. Enlarging by 0.25 per coordinate for registration and smoothing leaves this whole region inside a disk of radius 4.5 centered on $(5.03,0)$. For every retained box require a projected reference within 0.10 of that center, a scaled transverse separation $h\le0.060$ au for any allowed kick, and a least transverse singular value at least 0.75. The last condition uses the diagonal minus the absolute off-diagonal of each row of $JJ^\top$ after projecting onto $n^\perp$. Here $J$ is the transverse derivative at the reference, in projected au per scaled au.

Linearize there with the exact longitudinal component held fixed. Write $e$ for the norm of the resulting error in projected au. Taylor's theorem gives $e\le2.25h^2$. If either the actual point or the affine point reaches the aperture disk, $0.75h\le4.60/S+e\le0.000042+e$. Together the bounds give $h\le0.000057$ and $Se<0.001$ arcsec. [Trail.Weighted.localization](../../../lean/Paired.lean) checks that scalar implication. Points far from the aperture need no accurate linearization.

## What is transported

For a fixed $w$, a radial nonnegative **light-weighted** density in $u$ maps under the local affine map $L$ into a nonnegative function of elliptical radius squared. Absorb the constant area Jacobian and scalar radius normalization into the profile. A three-dimensional isotropic distribution with speed at most 50 m/s admits these slices. Dependence on release age, pressure, speed, and even the chosen longitudinal component can vary between slices. A distribution concentrated at a single speed is covered in the limit by smoothing radially from within the speed ball. The compactly smoothed aperture responses are continuous and bounded, so the inequality survives weak convergence of finite measures. That limiting argument is separate from the Lean integral result.

With transverse coordinate $u$ in the scaled plane, let $c_*=L(0,w)$ in arcsec. Normalize $(JJ^\top)^{-1}$ by its first diagonal entry. Call the off-diagonal entry $p$ and the determinant $q$. Put $b=-c_{*,y}$ and $d=-c_{*,x}+pb$. The squared radius is

$$ (x+d+py)^2+q(y+b)^2. $$

The constraints in [Trail.Family](../../../lean/Trail.lean) are

$$
d\ge-0.5,\quad b\ge-0.05,\quad -0.020\le p\le0.001,\quad
q\ge0,\quad q(b+0.665)\le1.30+0.410d .
$$

For the paired calculation we also check $0.995\le q\le1.615$. The search evaluates $b,d,p,q$ together throughout each box. The condition on light is important. Equal numbers of grains need not imply equal observed light if survival, scattering or illumination depend on direction.

## Enclosure arithmetic and checks

[patch.hpp](patch.hpp) represents each scalar by a quadratic in three independent variables in $[-1,1]$ and a symmetric remainder. Addition adds errors. Multiplication includes the discarded monomials of degrees three and four by the product of coefficient 1-norms for those terms, plus the input errors against the other polynomial and the product of errors. For an approximate reciprocal $u$ use $|1-au|/\inf a$. For a positive approximate square root $q$ use $|a-q^2|/\inf q$. Evaluate the series to $j=12$ on $|ks^2|\le4$, adding $10^{-18}$ to the remainder of each scalar power series or its derivative in the argument. For $i\ge1$ the first omitted term is at most $4^{13}/27!$, and subsequent ratios are below 0.006 including for the derivative.

The build uses binary64, no fast math, floating-point contraction disabled, relative allowances of $4\times10^{-14}$ on norms and basic operations, a tiny absolute floor and a strict positive margin over $10^{-10}$ in the final tests. This is a conservative implementation convention, without a machine proof of rounding. It leaves out uncertainties in the launch ephemeris and observation geometry.

## Numerical cross-checks

[Paired](paired-stress.csv) and [single-side](stress.csv) tables report independent evaluations of the enclosure coefficients in the original inertial frame. Each box contributes eight corners, the center and one random interior point to a check with an eccentric-anomaly propagator and complex-step derivative. A second check integrates the variational equations with DOP853 on 256 randomly selected boxes. The paired run has 75,786 zero-kick evaluations and 67,771 virtual references. No discrepancy exceeded the polynomial remainder even before adding the independent solver's allowance. The closest case used more than 99% of its allowance. These comparisons test the code. The argument for coverage between those points comes from the enclosures.

The portable calculation starts from the fixed launch table. Regenerating that table or performing the independent integrations requires the research archive described in [provenance](../../../PROVENANCE.md).

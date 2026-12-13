# A Bell-local interval above the all-POVM steering threshold

**Theorem.** For a single two-qubit singlet mixed with white noise, arbitrary finite
menus of arbitrary finite qubit POVMs on both sides are Bell local for
`0 <= v <= 501/1000`, using the published projective-locality bound of
Designolle et al. (Phys. Rev. Research 5, 043059, arXiv:2302.04721, eq. (4); we need
only 0.687). Without that computational input we prove `v <= 2501/5000`.
Neither statement settles the violation question at 13749/20000.

The idea is to mix two local models with **fixed** mixing probabilities but
**different** outcome weights in each branch. Requiring either branch to
preserve all the desired outcome weights separately is unnecessary. We prove
the needed simultaneous moment inclusion by separation. Its key estimate is
a quantitative surplus for the spherical model in terms of the diameter of
the active directions; the projective model pays for nearly antipodal cases.

## 1. Moment bodies and implementation

Write an effect as `p I + x.sigma`. A POVM has `sum p=1`, `sum x=0`,
`|x|<=p`. Let `K_v` consist of all tuples `(p_i,v x_i)` so obtained for a
fixed number of labels. For Bob's POVM `(b_j,y_j)` the probabilities we need
are `p_i b_j - v x_i.y_j`. Define two compact convex bodies:

* `H`: tuples `(E f_i(U), E U f_i(U))` for uniform unit sphere U in R^3
  and measurable probability vectors f. Compactness follows by weak-star
  compactness of the unit ball of L-infinity: positivity and normalization
  are weak-star closed and the finitely many moments continuous. Bob responds
  with `b_j - U.y_j`, so every tuple has precisely the required bilinear
  implementation, using its second entry in place of `v x_i`.
* `P_q`: convex hull of two-label tuples `(1/2, +/- q n/2)` for unit n,
  all other entries zero. Labels can coincide (add their contributions).
  This is a compact hull in finite dimension. These are projective tests
  with relabeling and visibility q.

We will show `K_s` is contained in `P_1` for `s=sqrt(2/3)`. Thus if projective
measurements are local at w, `P_q` has the same bilinear implementation
against **all** Bob POVMs for `q <= w s`: Bob locally randomizes projective
tests implementing `(b_j,s y_j)`; use the projective model at `q/s` (with a
shared independent sign flip if the projective model specifies correlators
only, so both marginals are unbiased). Explicitly, with local coin weights
`alpha_l, beta_r` and relabelings `A_l(a), B_r(b)` (`a,b in {-1,+1}`),
`sum_{l,r,a,b} alpha_l beta_r 1[A_l(a)=i] 1[B_r(b)=j] (1/4)(1 - (q/s) a b m_l.n_r)
= p_i^(2) b_j - (q/(4s))(2 x_i^(2)/q).(2 s y_j) = p_i^(2) b_j - x_i^(2).y_j`.
Lower visibilities follow by mixing in independent outcomes. All convex
decompositions of projective tests can be finite by Carathéodory, so one
projective model for the union of their finite menus suffices.

It therefore suffices to show, with t common to every setting,

    (1+t) K_v  subset  H + t P_q.                                  (1)

Use a shared branch bit of probabilities `1/(1+t), t/(1+t)` and the
corresponding local implementations. Averaging is linear in both entries of
Alice's tuple; Bob's marginal is the same in both branches. This is not a
hidden-state claim for the second branch.

## 2. Support functions and diameter

Test tuples against arbitrary scalar/vector coefficients `(a_i,B_i)` by
summing scalar products. The support functions are

    h_H = E max_i (a_i+B_i.U),
    h_Pq = max_ij (a_i+a_j+q |B_i-B_j|)/2,
    h_Kv = min_C max_i (a_i+v |B_i-C|).

The first follows by choosing a maximizing label measurably (first on ties),
the second by choosing a projective axis. For the third, subtracting C from
all vectors leaves the objective unchanged, giving the upper bound. A
minimizer exists by coercivity for v positive. If an active vector equals C,
a deterministic label attains the bound. Otherwise the unit directions
`n_i=(B_i-C)/|B_i-C|` of active labels contain zero in their convex hull:
if not, moving C slightly toward a strict separating direction decreases
every active term. Thus there are probabilities p with `sum p_i n_i=0`,
and `x_i=p_i n_i` attains the bound.

Subtract C and the optimal scalar value from the respective coefficients.
This normalizes `h_Kv=0` and preserves the support inequality in (1).
The active zero-vector case is immediate for both H and P. Otherwise keep
only active labels (lower bounds for H and P), with `B_i=r_i n_i`,
`a_i=-v r_i`. Scale to `min r_i=1`, write `R=max r_i`, and put
`d=max |n_i-n_j|/2`. Choose the balancing p on at most four labels by
Carathéodory. Then

    2 = sum_ij p_i p_j |n_i-n_j|^2 <= 4 d^2 (1-sum p_i^2) <= 3 d^2.

For a diameter pair, `|r_i n_i-r_j n_j| >= d(r_i+r_j)` by squaring.
In particular applying the normalization with `v=s` proves `K_s subset P_1`
by support comparison. More generally

    h_Pq >= -v, and h_Pq >= (q d-v) times [1 if q d>=v, else R].     (2)

The first bound uses a repeated minimum-radius label.

## 3. Two spherical estimates

Let `M=max n_i.U`. For fixed U the p-distributed scalar `Z=n_i.U` lies
in an interval of length L. Independent copies satisfy `E|Z-Z'|<=L/2`:
integrate `2 F(z)(1-F(z))` over the interval for its distribution function F.
By reflection `E_U L=2 E_U M`, and `E_U |a.U|=|a|/2`. Hence

    E M >= sum_ij p_i p_j |n_i-n_j|/2 >= 1/(2d),

using the squared-distance identity above. Partition by the maximizing
direction (combine equal directions, keeping any single representative). Each
cell lies in its own closed hemisphere since M is nonnegative by balance.
In polar coordinates around its axis every azimuth has a radial segment
`0 <= theta <= theta_max <= pi/2`: each inequality `(n_i-n_j).U>=0`
reads `tan(theta) (n_j.e_phi) <= 1 - n_j.n_i` on `[0, pi/2)`, which holds for
all `theta in [0, pi/2]` when `n_j.e_phi <= 0` and otherwise cuts out an
initial interval.
Thus with `z=cos(theta)` the integral of `z-1/2` along each ray against
spherical area is `integral_c^1 (z-1/2) dz = c(1-c)/2 >=0`.
Consequently weighting each cell's integral by its radius at least one
can only increase their sum. Choosing this cell's label in H yields

    h_H >= 1/(2d) - 1/2 - (v-1/2) R.                              (3)

For a second bound use the minimum-radius label everywhere, switching to
the maximum-radius one when advantageous. For `R=1` this gives `h_H >= -v`
directly. For `R>1` the expected gain is `E (D Z - v(R-1))_+ = (D - v(R-1))^2 / (4D)`,
with Z uniform on [-1,1] and `D = |R n_max - n_min| >= R-1`. Since its
derivative in D is `(1 - (v(R-1)/D)^2)/4 >= 0`, evaluating at `D=R-1` gives

    h_H >= -v + (R-1)(1-v)^2/4.                                   (4)

## 4. Exact parameter checks

Use the following terminating decimals as rationals:

| v | q | t | cutoff A | projective w |
|---|---|---|---|---|
| .501 | .560 | .18 | 10.5 | .687 |
| .5002 | .519 | .12 | 10.1 | 2/pi |

In both rows `q<=w sqrt(2/3)`. For `R>=A`, (4) and (2) suffice since
`(A-1)(1-v)^2/4 >= (1+t)v`. Otherwise set `e=(v-1/2)A`.
For `qd>=v`, (3) and (2) give at least
`1/(2d)-1/2-e+t(qd-v)` for `h_H+t h_Pq`. This decreases up to d=1
since `tq<1/2`, and there `t(q-v)>=e`.
For `qd<v` we need only

    1/(2d) + t A q d >= 1/2 + e + t A v.

In row one the left side increases for `d>=.816` and suffices already
at .816. In row two use AM-GM, i.e. `sqrt(2 t A q)` suffices.
All inequalities are checked by `verify_certificate.py`. This proves (1)
by finite-dimensional separation.

## 5. Independent projective input for row two

Here is a Krivine-type Gaussian rounding proof. For unit vectors a,b in
three dimensions, `sin(a.b)` is a cross inner product of unit vectors in
a real Hilbert space. Indeed powers `z^k` are unit tensor kernels. So is
`P3(z)=(5 z^3-3 z)/2`: take the symmetric tensor `a_i a_j a_k` minus
`(a_i delta_jk+a_j delta_ik+a_k delta_ij)/5` and multiply by `sqrt(5/2)`;
contraction gives P3. Rewrite `z-z^3/6` as `9z/10-P3(z)/15`. The sum
of absolute coefficients including the remaining sine series is at most
`9/10+1/15+(1/120)/(1-1/42)<1`. Use orthogonal direct sums weighted
by square roots of absolute coefficients, inserting signs on Bob's side,
and pad the two sides in mutually orthogonal new directions to unit norm.
For finite menus project a standard Gaussian in their finite span onto
these vectors and take signs, negating Bob's. The probability of different
unnegated signs is the angle divided by pi by planar rotation symmetry.
The resulting unbiased correlator is `-2 arcsin(sin(a.b))/pi=-2 a.b/pi`,
as required. The rational check uses `pi<22/7` (integrate
`x^4(1-x)^4/(1+x^2)` from 0 to 1 to obtain `22/7-pi>0`).

## Scope and background

The half-visibility steering benchmark is discussed by Renner
(arXiv:2309.12290) and Zhang and Chitambar (arXiv:2309.09960).
Issue #306 treats special menus at substantially higher visibility. This
result instead removes all menu restrictions; it does not replace those
higher restricted bounds. Only row one uses an external numerical theorem.

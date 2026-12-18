# Spiral selection on a screened polar shell

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Research note for review, 18 December 2026.

## 1. A symmetry question at the energy scale of a spiral

On a spherical shell a nearly tangential polar field can circulate around two poles. Close to a pole it can tilt in the normal direction to avoid a singularity. Curvature couples this tilt to the direction of the field on the rest of the sphere. A meridional component, however, creates electric charge. Can a texture with less symmetry improve on the best compromise between these effects?

Take mean radius one, screening length one and $h=\lambda\epsilon^3$ for fixed $\lambda>0$ and $\epsilon\downarrow0$. Write $I_h=(1-h/2,1+h/2)$, $\Omega_h=\{x:|x|\in I_h\}$. Minimize over all $P\in H^1(\Omega_h;S^2)$, with no prescribed trace, in the one-constant model
$$
 F(P)=\frac{1}{2h}\int_{\Omega_h}|\nabla P|^2\,dx
 +\frac{1}{2h\epsilon^2}\langle\rho,(-\Delta+1)^{-1}\rho\rangle,\qquad
 \rho=-\operatorname{div}(\mathbf1_{\Omega_h}P)
 \quad\text{on }\mathbb R^3.
$$
The screened inverse on all space has kernel $Y(d)=e^{-d}/(4\pi d)$. The distributional charge includes **both** faces. The permittivity and screening law are the same inside and outside. There is no separate anchoring or wall energy. The field is polar: opposite directions are distinct.

Let $m$ be the minimum and $m_{\rm ax}$ the minimum with
$P(Rx)=RP(x)$ for every rotation around the vertical axis (equality of fields almost everywhere). Both allow variation through the thickness and all mapping classes. The axis is immaterial by overall rotation invariance.

**Question.** For every fixed $\lambda>0$, is $m_{\rm ax}-m=o(\epsilon)$?

**Results for review.** With constants defined in Sections 4 and 6, we obtain
$$
 \begin{split}
 m_{\rm ax}&=2\pi(\log(2/\epsilon)+\gamma)+\epsilon\,H(\lambda)+o(\epsilon),\\
 H(\lambda)&=\min_{0\le s\le1}\{\lambda B s^2-A s\},\qquad
 s_*=\min\{1,A/(2\lambda B)\}.
 \end{split}
$$
Here $s$ is the magnitude of the meridional component away from the cores. A value strictly between zero and one gives a spiral. This expansion minimizes over profiles, **not** just a prescribed shape or a constant angle ansatz. We also reduce the unrestricted question to the unit sphere at error $o(\epsilon)$ and give a sufficient small-average criterion there. The unrestricted lower bound remains open.

### Physical context

Agoni et al. [1, Fig. 5 and Discussion] report localized and extended spiral textures, suggesting a role for size and thickness. Hard tangency and zero splay [2] remove the escape mechanism. Coupled vector and nematic order [3,4] allows other defect types. Here the amplitude is fixed and we isolate escape; we do not model splitting into half defects. The calculation is not a fit or a monotonicity claim about a material.

\newpage

## 2. Reduction retaining the charge of tangential splay

Magnetic shell models provide useful comparisons. Kravchuk et al. [5] link core polarity to the texture outside it. Sloika et al. [6] compare a two-parameter family and simulations for an unscreened magnetic shell. Their Appendix B uses a modified linear core profile (B3) and reports aspect ratio $2w^{5/2}$ to leading order in (B4), where $w$ is exchange length divided by inner radius. We do not import that approximation. For leading thin-film results see [7]. Here the tangential charge cost has coefficient $h/\epsilon^2$ by (2), and curvature couples to each escaped core at order $\epsilon$ by (4), (11). Balancing these gives our cubic scaling.

For $p\in H^1(S^2;S^2)$ write $p=v+c\nu$ with outward normal $\nu(x)=x$ and $v$ tangential. Let $\bar D$ differentiate along the sphere in Cartesian target coordinates, and put $q=\operatorname{div}_{S^2}v$. Define
$$
 \begin{aligned}
 Q(q)&=\frac12\iint_{S^2\times S^2} q(x)Y(|x-y|)q(y)\,dS_x\,dS_y,\\
 G(p)&=\frac12\int_{S^2} (|\bar D p|^2+\epsilon^{-2}c^2)\,dS
             +\lambda\epsilon Q(q).
 \end{aligned}
$$
Write $g,g_{\rm ax}$ for its minima with the same symmetry conventions. Then, for $L=1+|\log\epsilon|$,
$$
 |m-g|+|m_{\rm ax}-g_{\rm ax}|\le C_\lambda\epsilon^2 L.
 \tag{1}
$$

All four minima exist by the direct method. Indeed, bounded energy controls $H^1$ at fixed parameters, the unit constraint is closed under strong $L^2$ convergence, and equivariance is closed. Both charge forms are nonnegative continuous quadratic forms on the corresponding $H^1$ fields. For $Q$, the integral operator with kernel $Y$ is bounded on $L^2$ by the row integral bound. Positivity follows by solving the screened equation with sheet source $q\,dS$ (the trace estimate gives an $H^{-1}$ source), or by integrating positive Gaussian kernels using the heat representation of $Y$. The volume form is discussed next.

### A uniform energy estimate for a constant radial extension

For a field $W$ on the shell extended by zero write
$$
 \mathcal D(W)=\langle-\operatorname{div}W,(-\Delta+1)^{-1}(-\operatorname{div}W)\rangle .
$$
It is a squared seminorm bounded by $\|W\|_2^2$, by the Fourier multiplier $\xi\otimes\xi/(1+|\xi|^2)$. Moreover
$$
 \|W\|_2^2-\mathcal D(W)
 =\|W\|_{H^{-1}}^2+\|\operatorname{curl} W\|_{H^{-1}}^2
$$
with the same inhomogeneous multiplier $(1+|\xi|^2)^{-1}$ for squared norms.

Extend $p$ constantly along each ray across $I_h$, denoting the extended tangential and normal parts by $V$ and $C$. We prove, with constants uniform for $0<h<1/2$,
$$
 \begin{aligned}
 \mathcal D(V)&=2h^2 Q(q)+O(h^3\|q\|_2^2),\\
 \mathcal D(C)&=h\|c\|_2^2+
 O\left(h^3\|c\|_2^2+h^2\|c\|_{H^{1/2}}^2\right),\\
 |\mathcal D(V+C)-\mathcal D(V)-\mathcal D(C)|&\le C_0 h^2\|q\|_2\|c\|_2 .
 \end{aligned}
 \tag{2}
$$
Norms on the right are on $S^2$.

For $V$ the divergence is $q(x)/r$ at $rx$, with no face contribution. For $r,s\in I_h$ write $d=|x-y|$, $D=|rx-sy|=\sqrt{(r-s)^2+rsd^2}$. Both row and column integrals of
$|rsY(D)-Y(d)|$ are $O(h)$. Indeed $dS_y$ integrates a function of $d$ with weight $2\pi d\,dd$. Up to $d=h$ bound by $C_0/d$; beyond, $|D-d|\le C_0(hd+h^2/d)$ and $|Y'|\le C_0/d^2$ at comparable distances. This proves the first estimate by the Schur bound and integration in $r,s$.

For $C$, its curl has no face term, since the jumps are normal; inside it is $r^{-1}\nabla_S c\times\nu$. The trace $H^1(\mathbb R^3)\to H^{1/2}(S^2)$ on any of the scaled spheres is uniformly bounded by rescaling the trace theorem. Pairing with a test field on each sphere, using that a first derivative maps $H^{1/2}$ to $H^{-1/2}$, gives
$\|C\|_{H^{-1}}+\|\operatorname{curl} C\|_{H^{-1}}\le C_0 h\|c\|_{H^{1/2}}$.
Now $\|C\|_2^2=(h+h^3/12)\|c\|_2^2$. This proves the second line.

For the mixed term transfer the divergence of $C$ onto the potential of $-\operatorname{div}V$. The kernel is a radial derivative $\partial_s Y(D)$ times bounded radial weights. Its absolute value is at most
$$
 C_0\frac{|r-s|+d^2}{((r-s)^2+d^2)^{3/2}} .
$$
This has bounded row and column integrals even as $r-s\to0$, by the same angular measure. This argument includes the interaction with the faces and follows first for smooth angular fields by the locally integrable gradient of $Y$ and then by density. In particular we have not discarded a normal charge by treating the two faces separately.

### Passing to minima

Suppose the angular Dirichlet energy is $O(L)$ and either $F$ on the constant extension or $G$ is $O(L)$. Then $\|c\|_2=O(\epsilon\sqrt L)$. For $G$ this is immediate. For $F$ use first $\|c\|_{H^1}+\|q\|_2=O(\sqrt L)$ in (2), so that $h\|c\|_2^2\le O(h\epsilon^2 L+h^2L)$. Interpolation now gives $\|c\|_{H^{1/2}}^2=O(\epsilon L)$. Dividing (2) by $2h\epsilon^2$ and using $h=\lambda\epsilon^3$ gives
$$
 |F(p\text{ extended})-G(p)|\le C_\lambda\epsilon^2 L.
$$
The angular exchange integrates exactly because radial area and inverse metric factors cancel. Both surface minima are $O(L)$ by rounding the azimuthal field inside polar caps of radius $\epsilon$ (rotate from normal to azimuthal linearly in colatitude measured from each pole, so $q=0$). The extension proves the upper estimates of (1).

Conversely take a volume minimizer. Choose a radial slice $p$ with angular energy at most its radial average. In the equivariant case almost all slices inherit equivariance by taking a countable dense set of rotations and using continuity of the action. If $W$ is its constant extension, the one-dimensional fundamental theorem on rays and the radial exchange bound give
$$
 h^{-1/2}\|P-W\|_2\le C_\lambda h\sqrt L .
$$
Since $\mathcal D(P)^{1/2}\le C_\lambda\epsilon\sqrt{hL}$, the change of the normalized charge energy is at most $C_\lambda(h/\epsilon+h^2/\epsilon^2)L$. Dropping the radial exchange and using the constant extension estimate proves (1). This slice argument requires neither a pointwise polar axis nor a projection of a small average back onto the target sphere.

## 3. Curvature and the energy on a meridian

Write $p=a e_\phi+b e_\theta+c\nu$ with colatitude $\theta$ and longitude $\phi$. Equivariance means $w=(a,b,c)$ is independent of $\phi$. For the moment assume this. Then $q=b'+b\cot\theta$. The local part of $G$ is
$$
 E(w)=\pi\int_0^\pi \left[ |w'|^2+
 \frac{1-c^2}{\sin^2\theta}+(2+\epsilon^{-2})c^2+
 4c(b'+b\cot\theta)\right]\sin\theta\,d\theta .
 \tag{3}
$$
Indeed the colatitude derivative has squared norm $a'^2+(b'+c)^2+(c'-b)^2$, and the azimuthal contribution is $[a^2+(b\cos\theta+c\sin\theta)^2]/\sin^2\theta$. Integrating the $-2bc'$ term by parts gives (3); the pole terms vanish by boundedness. The nonnegative terms before the cross term are integrable whenever the original energy is finite, using the two derivative formulas.

On each hemisphere let $t$ be distance in angle from its pole. Use the coordinate
$$
 r=R\tan(t/2),\quad R=2/\epsilon,\quad
 k=(1+r^2/R^2)^{-1},\quad d t=\epsilon k\,dr,\quad
 \sin t=\epsilon r k,\quad \cos t=2k-1 .
$$
We use $r$ from now on for this scaled polar coordinate, not the three-dimensional radius. With dots denoting its derivatives put
$$
 \begin{aligned}
 J_\epsilon(w)&=\int_0^R \left[r|\dot w|^2+
               (1-c^2)/r+r V_\epsilon c^2\right]dr,\qquad
 V_\epsilon=(1+2\epsilon^2)k^2,\\
 T_\epsilon(w)&=\int_0^R k c\,[r\dot b+(2k-1)b]\,dr.
 \end{aligned}
$$
The sign of the last term reverses in the south because $e_\theta$ is always directed southward:
$$
 E(w)=\pi(J_\epsilon^N+J_\epsilon^S)+
        4\pi\epsilon(T_\epsilon^N-T_\epsilon^S).
 \tag{4}
$$
Cauchy gives $|T_\epsilon|\le C J_\epsilon$ using $V_\epsilon\ge1/4$. In particular low energy gives $J_\epsilon=O(L)$, but the resulting logarithmic bound for $T_\epsilon$ is not sharp enough.

## 4. The scalar vortex and the reference energy

For locally absolutely continuous $f:(0,\infty)\to[0,\pi/2]$ minimize
$$
 \mathcal J(f)=\int_0^\infty \left[
 r\dot f^2+\frac{\sin^2 f-\mathbf1_{r>1}}{r}+r\cos^2 f\right]dr .
 \tag{5}
$$
Write $f_0$ for the unique minimizer and $\gamma$ for its value. This is a radial escaped core. It does not assume that radial profiles minimize a general two-dimensional disk problem. For related local minimality results see [8].

Here are details supporting this definition. The integrand is nonnegative on both intervals cut at one. A profile reaching $\pi/2$ at one with linear rise gives finite energy. Compactness on closed subintervals of $(0,\infty)$ and lower semicontinuity give a minimizer. In $\log r$ coordinates finite energy implies $f(-\infty)=0$ and $f(+\infty)=\pi/2$ in that variable: the derivative is square integrable, as are the deviations on the two tails. Folding a real angle by $\arcsin|\sin f|$ preserves the potential and does not increase the gradient energy. Thus ordinary compactly supported variations give
$$
 \ddot f+\dot f/r=(1/r^2-1)\sin f\cos f.
 \tag{6}
$$
A minimizer is smooth in the open interval and strictly between the endpoints there by uniqueness for the initial-value problem.

For uniqueness put $z=\sin^2 f$. The potential is affine in $z$ and the gradient integrand equals
$$
 \frac r4\left(\frac{\dot z^2}{z}+\frac{\dot z^2}{1-z}\right).
$$
Each quotient is convex as a quadratic divided by a positive variable. For two minimizers an average in $z$ is admissible and forces equality in both convexities almost everywhere. Thus the ratios $\dot z/z$ agree for the two profiles and so do the ratios $\dot z/(1-z)$. This gives equal derivatives and, from the endpoint limits, equal profiles.

For large $r$, $u=\pi/2-f_0$ satisfies $\ddot u+\dot u/r\ge u/2$. Comparison with a multiple of $e^{-r/2}$ gives exponential decay. The same holds with possibly smaller exponent for $\dot u$ by integrating $(r\dot u)'$ from infinity (the limiting flux must vanish, or $u$ could not tend to zero). In particular
$$
 \begin{split}
 I&=\int_0^\infty \cos f_0\,(r\frac{d}{dr}(\sin f_0)+\sin f_0)\,dr\\
 &=\int_0^\infty\left[\sin f_0\cos f_0+
        \int_{\sin f_0}^1\sqrt{1-y^2}\,dy\right]dr>0,\qquad A=8\pi I .
 \end{split}
 \tag{7}
$$
Integration by parts gives the second line, with vanishing boundary terms. Also $\int_0^\infty r\cos^2 f_0\,dr=1/2$: replacing $f_0(r)$ by $f_0(r/s)$ changes (5) by $-\log s+(s^2-1)\int r\cos^2 f_0\,dr$, stationary at $s=1$.

### A uniform lower estimate, including long tails

For any profile with $J_\epsilon=O(L)$, set $f=\arccos|c|$. This has $|\dot f|\le|\dot w|$ by spherical distance. The angular derivative excess $|\dot w|^2-\dot f^2$ is nonnegative. We claim
$$
 J_\epsilon\ge \log R+\gamma-C\epsilon^2 .
 \tag{8}
$$
First minimize the scalar version of $J_\epsilon$ (replace $|\dot w|^2$ by $\dot f^2$) with a free endpoint at $R$. Insertion of $f_0$ gives upper bound $\log R+\gamma+O(\epsilon^2)$ since
$|V_\epsilon-1|\le C\epsilon^2(1+r^2)$.
Existence follows as above, with natural condition $\dot f(R)=0$ for a scalar minimizer. The Euler equation has $V_\epsilon$ in place of 1 in (6).

Subtracting $\log R$ at $r=1$ shows that
$$
 \int_0^R r(\dot f^2+\cos^2 f)\,dr+
       \int_0^1 \sin^2 f\,\frac{dr}{r}\le C,
$$
since $V_\epsilon-1/r^2\ge 1/8$ on $[3,R]$ and any negative part on $[1,3]$ is bounded. On each unit interval starting at $r\ge3$ the one-dimensional Sobolev inequality therefore gives $u=\pi/2-f=O(r^{-1/2})$ (use the last full interval near $R$). Hence for a fixed large $r_0$ we have $\ddot u+\dot u/r\ge u/16$ on $[r_0,R]$. A supersolution is
$$
 C\left(e^{-(r-r_0)/8}+e^{-(2R-r-r_0)/8}\right)
$$
with derivative zero at $R$, for $r_0$ large enough. The comparison follows by testing the differential inequality for the positive part of the difference, with measure $r\,dr$. Thus the scalar minimizer has a uniform exponential tail for $u$. Replacing $V_\epsilon$ by one costs $O(\epsilon^2)$, and continuing $u$ linearly to zero over $[R,R+1]$ costs exponentially little in the renormalized integral. This proves (8).

## 5. Passing the curvature term through the core limit

Consider any sequence with $J_\epsilon\le\log R+\gamma+\delta$, $0\le\delta\le C\sqrt\epsilon$. The following estimates are for one hemisphere. They will also allow us to treat individual meridians.

**Tail bound.** The preceding subtraction of $\log R$ works for $w$ too, giving uniform bounds on $\int r(|\dot w|^2+c^2)$ and $\int_0^1(1-c^2)/r$. For $8\le D\le \epsilon^{-1/2}$,
$$
 \int_D^R r(|\dot w|^2+c^2)\,dr
       \le C(\delta+D^{-1}+\epsilon^2 D^2).
 \tag{9}
$$
Indeed, take $d\in[D/2,D]$ with $c(d)^2\le C/D^2$ by averaging. Up to $d$ use the folded angle and change $V_\epsilon$ to one at cost $O(\epsilon^2 D^2)$. Continue the angle linearly to $\pi/2$ over a unit interval, then constantly. This costs at most $C/D$ beyond $d$ in (5). Thus the renormalized integral up to $d$ was at least $\gamma-C/D-C\epsilon^2 D^2$. What remains beyond $d$ controls the left side of (9). In addition, (8) applied to the folded scalar part yields
$$
 \int_0^R r(|\dot w|^2-\dot f^2)\,dr\le\delta+C\epsilon^2.
 \tag{10}
$$

**Profile and rotation.** After subselection the folded angles converge locally uniformly on $(0,\infty)$ to $f_0$. Indeed any limit has (5) at most $\gamma$ by weak lower semicontinuity on compact intervals, then exhaustion: the omitted terms near zero and beyond 3 in the renormalized integrals are nonnegative. Likewise $w$ converges locally uniformly and weakly in $H^1$ on compact subintervals. The sign of the limiting $c$ is constant by strict positivity of $\cos f_0$. On intervals where $\sin f$ stays positive write $(a,b)=\sin f\,d_\epsilon$ with $d_\epsilon\in S^1$. The excess in (10) there is $\sin^2 f\,|\dot d_\epsilon|^2$. Hence the limiting profile is
$$
 (d\sin f_0,\sigma\cos f_0),\qquad d\in S^1,\quad \sigma\in\{1,-1\}.
$$

There is also convergence to $(d,0)$ on every fixed angular belt away from the pole, uniformly up to the equator. In fact the local unit interval bound $|c(r)|\le C/\sqrt r$ holds again at large $r$. Starting at fixed large $r_0$, (10) and Cauchy give total oscillation of $d_\epsilon$ at most $C[(\delta+C\epsilon^2)\log R]^{1/2}$ on $[r_0,R]$. In particular the two hemispheres of a continuous meridian have the same limiting $d$ by matching at the equator.

**Torque.** We obtain
$$
 T_\epsilon(w)\longrightarrow \sigma d_2 I.
 \tag{11}
$$
On fixed compact subintervals this follows by the profile convergence and weak derivative convergence. At the origin up to $\eta$, the derivative term is bounded by $C\eta$ by Cauchy and $|c|\le1$, and the other by $\eta$. The derivative term beyond $D$ is small by (9). For the remaining term we need a bound on $\int_D^R |c|\,dr$, not just on $\int_D^R r c^2\,dr$. On each dyadic interval starting at $s$ up to $\epsilon^{-1/2}$, Cauchy and (9) give the bound
$C(\sqrt\delta+s^{-1/2}+\epsilon s)$.
Summing up to $\epsilon^{-1/2}$ costs $C(D^{-1/2}+\sqrt\delta L+\sqrt\epsilon)$. On the rest use (9) at $\epsilon^{-1/2}$ and Cauchy with $\int dr/r\le C L$, costing $O(\epsilon^{1/4}\sqrt L)$. This proves (11) and in particular excludes an extra term from intermediate scales.

## 6. The selected angle

Define, with respect to the chosen axis,
$$
 B=Q(\cot\theta).
$$
This is finite: $\cot\theta\in L^{3/2}(S^2)$ and the kernel is uniformly in $L^{3/2}$ in either variable. Indeed the associated integral operator maps $L^1$ into $L^{3/2}$ and $L^3$ into $L^\infty$, hence $L^{3/2}$ into $L^3$. It is strictly positive on this nonzero charge, for instance by the heat representation: each Gaussian quadratic form is positive for a nonzero finite signed measure by Fourier transformation.

For near-minimal hemispheres as in Section 5 the charges $b'+b\cot\theta$ satisfy
$$
 Q(b'+b\cot\theta)\longrightarrow d_2^2 B .
 \tag{12}
$$
Indeed $b\cot\theta\to d_2\cot\theta$ strongly in $L^{3/2}$ by dominated convergence. The derivatives $b'$ are bounded in $L^2(dS)$ by the uniform bound on $\int r|\dot w|^2$ and converge weakly to zero by local distributional convergence away from the poles. The integral operator of $Q$ is compact on $L^2$: cutting out distances below $\eta$ leaves a square integrable kernel and costs $O(\eta)$ in operator norm. Thus $Q(b')\to0$; the mixed term tends to zero by positivity.

**Upper bound.** Choose a constant $d$, and on each hemisphere use $(a,b)=d\sin f_0$, $c=\sigma\cos f_0$ in the scaled variable, cutting $f_0$ to $\pi/2$ over $[R-1,R]$ at exponentially small cost. These are admissible fields: finite weighted energy gives $H^1$ off the poles with finite Dirichlet integral and bounded components, hence $H^1$ across the poles by cutoffs. Their $J_\epsilon$ are $\log R+\gamma+O(\epsilon^2)$. Choose signs so $d_2(\sigma_N-\sigma_S)=-2|d_2|$. Equations (4), (11) and (12) give the upper estimate of Section 1 for every $s=|d_2|$ by (1).

**Lower bound.** For an axial surface minimizer the upper estimate, positivity of $Q$ and the rough torque bound after (4) give $J_\epsilon^N+J_\epsilon^S\le2(\log R+\gamma)+O(\epsilon L)$. By (8) each term meets the hypothesis of Section 5. Take subsequences as there. By (8), (11) and (12),
$$
 \liminf \frac{g_{\rm ax}-2\pi(\log R+\gamma)}{\epsilon}
 \ge \lambda B d_2^2+4\pi I d_2(\sigma_N-\sigma_S)\ge H(\lambda).
$$
Apply this on a subsequence attaining the lower limit. This proves the expansion, by (1), and the formula for $s_*$ follows by strict convexity. The same selection holds for axial surface fields within $o(\epsilon)$ of the minimum. For volume minimizers it applies to the selected slices of Section 2, to which the fields are close in thickness-normalized $L^2$. This does not assert pointwise regularity in the volume.

\newpage

## 7. How much symmetry is sufficient?

Write $\langle\cdot\rangle_\phi$ for longitude average at fixed latitude and $p_\perp$ for the projection of the **Cartesian** field onto the horizontal plane (not the tangent plane). Set
$$
 \mathcal M(p)=\pi\int_0^\pi
        |\langle p_\perp\rangle_\phi|^2\frac{d\theta}{\sin\theta}.
$$
This can be infinite. The condition below is sufficient only. It is inspired by the latitude-average penalty of Di Fratta, Slastikov and Zarnescu [9, (1.1)]. Our actual charge term is not that penalty.

**Criterion.** For the fixed $\lambda$, suppose that there are surface fields $p_\epsilon$ within $o(\epsilon)$ of $g$ and axes, possibly depending on $\epsilon$, for which $\mathcal M(p_\epsilon)=o(\epsilon)$. Then $m_{\rm ax}-m=o(\epsilon)$. More generally if $G(p_\epsilon)\le g_{\rm ax}+o(\epsilon)$ and $\mathcal M=O(\epsilon)$ then
$$
 G(p_\epsilon)+\mathcal M(p_\epsilon)\ge
 2\pi(\log R+\gamma)+\epsilon H(\lambda)-o(\epsilon).
 \tag{13}
$$
This permits dependence on longitude. For instance, rotating the tangential coefficients of a trial field by a small multiple of $\cos(2\phi)$ on an interior belt preserves zero horizontal mean by the half-turn symmetry.

### Separation into meridians

Rotate the axes to the vertical. For a general field, the exact azimuthal term in the local energy is $(1/2)\int|\partial_\phi p|^2\,d\theta\,d\phi/\sin\theta$. In (3) its replacement before integration by parts is $(1/2)\int |p_\perp|^2\,d\theta\,d\phi/\sin\theta$ for the averaged meridian energies. By the circle Poincaré inequality the replacement is integrable when $\mathcal M$ is finite, and
$$
 G(p)+\mathcal M(p)\ge \langle E(w(\cdot,\phi))\rangle_\phi+
 Z+\lambda\epsilon Q(q),\quad
 Z=\frac12\int\frac{|\partial_\phi p_z|^2}{\sin\theta}\,d\theta\,d\phi .
 \tag{14}
$$
Here $p_z=p\cdot e_z$ and $q$ is the actual surface divergence. Thus almost every meridian has finite energy as a profile in (3). No assumption is made about how the profiles are joined at the poles.

Use the rough bound $|T_\epsilon|\le C J_\epsilon$, (8) and the assumed upper bound. Set $j_0=\log R+\gamma-C\epsilon^2$ with the constant from (8). It follows that
$$
 Z=O(\epsilon L),\qquad
 \langle (J_\epsilon^N-j_0)+(J_\epsilon^S-j_0)\rangle_\phi
     =O(\epsilon L).
$$
Exclude longitudes where this nonnegative sum exceeds $\sqrt\epsilon$. Their fraction is $O(\sqrt\epsilon L)$. On this set the integral of the sum of the two $J_\epsilon$ with respect to normalized longitude is $O(\sqrt\epsilon L^2+\epsilon L)=o(1)$. Thus even the rough torque bound makes the integrated torque from excluded meridians $o(1)$.

On the retained meridians use $x_\epsilon(\phi)$ equal to the equatorial trace of $b$ and set it to zero on the excluded set. By Section 5, uniformly on retained meridians,
$$
 b(\theta,\phi)-x_\epsilon(\phi)=o(1),\quad c=o(1)
 \quad\text{on fixed interior belts},\qquad
 4\pi(T_\epsilon^N-T_\epsilon^S)\ge -A |x_\epsilon(\phi)|-o(1).
$$
Uniformity follows by contradiction: any sequence violating an estimate admits a further subsequence satisfying the profile and torque limits. The trace uses the continuous representative on each regular meridian away from the poles.

### Why averaging the charge is not enough by itself

Meridians with opposite $b$ could cancel in the mean charge but each benefit from its own core signs. The term $Z$ prevents this. Indeed $p_z=c\cos\theta-b\sin\theta$ differs from $-x_\epsilon(\phi)\sin\theta$ by $o(1)$ in $L^2$ on the belt $[\pi/3,2\pi/3]$, including the excluded fraction by boundedness. Since $Z\to0$, the longitude fluctuation of $p_z$ also tends to zero there by Poincaré. Hence the variance of $x_\epsilon$ tends to zero. Pass to a subsequence where its mean tends to $x\in[-1,1]$; then $\langle|x_\epsilon|\rangle_\phi\to |x|$.

Averaging over rotations about the axis lowers $Q$ by convexity and rotation invariance. The resulting charge is $\bar b'+\bar b\cot\theta$ for $\bar b=\langle b\rangle_\phi$ since the azimuthal derivative integrates to zero. The meridian estimates give $\bar b\to x$ almost everywhere on the sphere and $\int_0^\pi|\bar b'|^2\sin\theta\,d\theta=O(1)$. For the latter bound use $\int r|\dot w|^2\le C$ on each retained hemisphere and the vanishing integrated $J_\epsilon$ on the excluded set. Thus the compactness argument of (12) gives $\liminf Q(q)\ge B x^2$.

Inserting the estimates in (14) and using (8) yields the lower coefficient $\lambda B x^2-A|x|\ge H(\lambda)$, which proves (13) and the criterion by (1). We cannot infer small $\mathcal M$ merely from two limiting antipodal cores. Even a small nonzero horizontal mean persisting to a pole would make $\mathcal M$ infinite.

## 8. Checking the scale of the transition: the core term

The attached verifier gives
$$
 30.383<A<30.483,\qquad 4.35975<B<4.35977,\qquad
 \boxed{\quad 3.484< A/(2B)<3.496 .\quad}
$$
These are bounds on the axial prediction. Here are details of the certificate.

For $d=0.234,0.238$ respectively and $\alpha=0.224$, $j=-0.043$, $g_0=0.088$, define
$$
 z=r+\frac{d}{\sqrt\alpha}\operatorname{arsinh}(\sqrt\alpha\,r)
       +\frac{j}{\sqrt{g_0}}\arctan(\sqrt{g_0}\,r),
 \qquad f_d=\arcsin(\tanh z).
$$
Write $p=\dot z$, $h_0=-\ddot z/r$. Locally in this section $p$ denotes the slope. We have $p>1$ by $d+j\sqrt{\alpha/g_0}>0$ and $\alpha>g_0$. Dividing the negative of (6) in residual form by $\operatorname{sech} z$ gives
$$
 \mathcal R=(p^2-1)\tanh z+r h_0+
              (\tanh z-rp)/r^2 .
$$
For the first curve $\mathcal R<0$ throughout $r>0$; for the second $\mathcal R>0$.

### Why these are barriers

Use convexity of (5) in $y=\sin^2 f$. On any compact interval the first variation at $y_d$ against an increment $\xi$, after integration by parts, has interior integrand
$$
 \frac{r\,\operatorname{sech} z\,\mathcal R}{\sin f_d\cos f_d}\,\xi
$$
and endpoint term $[r\dot f_d\,\xi/(\sin f_d\cos f_d)]$. For a subsolution compare it with the minimum of $y_d$ and $y_0=\sin^2 f_0$, taking their difference (minimum minus barrier) as the increment. Its sign makes the interior term nonnegative. The endpoint terms tend to zero: the coefficient is bounded near zero and $O(r)$ at infinity, and both profiles have the same endpoint limits with exponential approach at infinity. The supporting inequality on compact intervals thus gives
$\mathcal J(\min(f_d,f_0))\ge\mathcal J(f_d)$.
The energies of the minimum and maximum sum to those of the two original profiles. Therefore $\max(f_d,f_0)$ also minimizes (5), so uniqueness implies $f_d\le f_0$. Reverse minimum and maximum for the supersolution. This avoids relying on an unproved ordering of shooting solutions.

### Interval tests

All constants in the two curves are rational. The tests in the verifier use the following enclosures, with the differential inequalities decided by strict interval signs.

- For $0<r\le 1/64$ enclose $\mathcal R/r$. The ratio $z/r$ is an average of $p$ over this range, and $(z-rp)/r^3=\int_0^1 t^2 h_0(rt)\,dt$. Use
$$
 |\tanh z-z|\le z^3/3,\qquad
 0\le\tanh z-z+z^3/3\le 2z^5/15 .
$$
  These follow by integrating $0\le\tanh u\le u$ in the derivative of $\tanh u-u$ and then using $0\le u^2-\tanh^2 u\le 2u^4/3$.
- On $[1/64,1]$ evaluate $\tanh z-rp$ at each interval midpoint with a mean-value enclosure using derivative $r^2 h_0-p\tanh^2 z$.
- On $r\ge1$ use $x=1/r$ and $W=r(p-1)=d/\sqrt{x^2+\alpha}+jx/(x^2+g_0)$. Then
$$
 r\mathcal R=(2W+xW^2+x)\tanh z+r^2 h_0-1-xW,\quad
 r^2 h_0=\frac{d\alpha x}{(x^2+\alpha)^{3/2}}+\frac{2jg_0x^2}{(x^2+g_0)^2}.
$$
  For an interval touching zero use $1-2e^{-2/x_{\max}}\le\tanh z\le1$, since $z\ge r$.

The second integrand for $I$ in (7) equals
$\frac12(\pi/2-f+\sin f\cos f)$, decreasing as a function of $f$. On a barrier this becomes
$\arctan(e^{-z})+\tanh z/(2\cosh z)$,
decreasing with $r$ and bounded by $2e^{-r}$. The lower sum on $[0,16]$ has step $1/4096$; adding $\pi/(4\cdot4096)$ and $2e^{-16}$ covers the discretization and tail. Use the higher angle for the lower integral.

## 9. Checking the scale of the transition: the charge term

For $n=2k+1$, define
$$
 u_k=4^{-k}\binom{2k}{k},\qquad
 C_n=\pi u_k^2\frac{n}{n+1},\qquad
 y_n=I_{n+1/2}(1)K_{n+1/2}(1),
$$
using modified Bessel functions. Then
$$
 B=\frac{\pi}{2}\sum_{k\ge0}(2n+1)y_n C_n^2 .
 \tag{15}
$$
Indeed $\int_0^\pi \cos\theta\,P_n(\cos\theta)\,d\theta=C_n$ for the Legendre polynomial of odd degree $n$, and vanishes for even degree. To see this integrate the generating function, factoring it into $(1-t e^{i\theta})^{-1/2}(1-t e^{-i\theta})^{-1/2}$ and extracting the first cosine. The two exponent pairs differing by one give $\pi u_k u_{k+1}$.

The single layer with kernel $Y$ acts on each spherical harmonic of degree $n$ by $y_n$. Indeed solve $(-\Delta+1)U$ equal to that harmonic times surface measure: continuity, regularity at zero, decay and a unit negative radial derivative jump give the radial factor
$$
 \frac{I_{n+1/2}(\min(r,1))K_{n+1/2}(\max(r,1))}{\sqrt r}
$$
by the Bessel Wronskian [11]. The normalized zonal harmonic has prefactor $\sqrt{(2n+1)/(4\pi)}$, giving (15). To justify the sum for a charge not in $L^2$, first apply spherical heat smoothing. Its coefficients acquire factors $e^{-t n(n+1)}$. Let $t\downarrow0$ using monotone convergence on the series and strong $L^{3/2}$ continuity on the integral.

For the tail one has
$$
 1-\frac{2}{(2n-1)(2n+3)}\le (2n+1)y_n\le1 .
$$
Indeed for a normalized harmonic as source, $y_n$ equals the maximum over trial potentials of twice the pairing with the source minus the integral of $|\nabla U|^2+U^2$ in space. Dropping $U^2$ gives the Coulomb value $1/(2n+1)$; testing with that Coulomb potential loses at most its squared norm
$(2n+1)^{-2}[(2n+3)^{-1}+(2n-1)^{-1}]$,
by its radial forms $r^n/(2n+1)$ inside and $r^{-n-1}/(2n+1)$ outside.

For $k\ge1$, Wallis integrals give
$1/(\pi(k+1/2))\le u_k^2\le1/(\pi k)$
by comparing integrals of $\sin^{2k}$ to the adjacent odd powers. Hence $1/(k+1)\le C_n\le1/k$. For $k\ge K=512$ the sum before the factor $\pi/2$ is bounded below by
$[1-2/((4K+1)(4K+5))]/(K+1)$ and above by $1/(K-1)$ by the integral test.

### Independent numerical diagnostics

A separate calculation solves (6) in log radius and integrates the first expression in (7). It checks the mass identity after (7). For $B$ the code integrates the kernel directly. After reducing the two longitudes to their difference and using interchange of colatitudes and equatorial reflection, let $m$ be the mean colatitude and $mt$ the half-difference, with longitude difference $\pi u$. Then
$$
 B=2\pi\int_0^{\pi/2}m\,dm\int_0^1\!\int_0^1
    (\cos^2m-\sin^2(mt))\,\frac{e^{-D}}{D}\,dt\,du,
$$
where $D^2/4=\sin^2(mt)+(\sin^2 m-\sin^2(mt))\sin^2(\pi u/2)$. Here the change of colatitudes contributes $2m$, with a further factor of four from ordering and reflection. Splitting the square into two triangles and using $\max(t,u)$ as one integration variable handles the diagonal singularity. The results $A\simeq30.44951$, $B\simeq4.35976148$ give a threshold near $3.4921$. These decimals are diagnostic; only the intervals in Section 8 are certified by the analytic estimates and the ball computation.

## 10. The remaining gap

For comparison, deleting $\lambda\epsilon Q$ in $G$ gives Problem 3 of Ignat and Jerrard [10] with their potential $F(t)=2|1-t|$. The minimum changes by at most $O(\epsilon L)$, by testing the deletion minimizer and using the $L^2$ kernel bound and $\|q\|_2^2\le C(1+\|\bar D p\|_2^2)$. Their Theorem 11.1, the discussion of (22)–(24) and the minimum expansion at the end of Section 12 therefore imply $m=2\pi\log(1/\epsilon)+C_*+o(1)$, with the same constant as for their surface problem. The limiting vortex locations minimize at antipodes and the shape term does not select a constant tangent phase on the round sphere.

This argument gives no accuracy at order $\epsilon$. In particular their disk core cost (27) is defined by unrestricted minimization. We do not identify it with a radially restricted cost by invoking a local stability theorem. The question concerns all possible savings, including in the cores and in the region joining them. An answer giving an axial minimizer at a few thicknesses or a lower energy than one fixed trial shape would not settle it.

### References

1. C. B. Agoni et al., [Exotic topological defects and director fields in free-floating spherical ferroelectric nematic liquid crystal shells](https://arxiv.org/pdf/2606.21231v1), Figs. 3, 5 and pp. 9–10.
2. E. G. Virga, [Splay ostracism on ferroelectric nematic shells](https://arxiv.org/pdf/2611.08027v1), (9)–(11), (17), Theorem 1.
3. S. Yi et al., [Hybrid Topological Defects in Ferroelectric Nematic Fluids](https://arxiv.org/pdf/2511.22806v3).
4. L. Paik and J. V. Selinger, [Theory of hybrid defects, with coupled orientational order parameters, on flat and curved surfaces](https://arxiv.org/pdf/2603.12474v1), Fig. 4.
5. V. P. Kravchuk et al., [Out-of-surface vortices in spherical shells](https://arxiv.org/pdf/1202.6002v2), (2)–(7).
6. M. I. Sloika et al., [Geometry induced phase transitions in magnetic spherical shell](https://arxiv.org/pdf/1609.08555v2), ansatz (3), Fig. 5 and Appendix B.
7. G. Di Fratta, [Dimension reduction for the micromagnetic energy functional on curved thin films](https://arxiv.org/pdf/1609.08040v3), Theorem 1.
8. R. Ignat and L. Nguyen, [Local minimality of $\mathbb R^N$-valued and $\mathbb S^N$-valued Ginzburg–Landau vortex solutions in the unit ball $B^N$](https://arxiv.org/pdf/2111.07669v1), Theorem 1.3.
9. G. Di Fratta, V. V. Slastikov and A. D. Zarnescu, [Sufficient conditions for the existence of minimizing harmonic maps with axial symmetry in the small-average regime](https://arxiv.org/pdf/2307.12934v1), (1.1) and Theorem 1.
10. R. Ignat and R. L. Jerrard, [Renormalized energy between vortices in some Ginzburg-Landau models on 2-dimensional Riemannian manifolds](https://arxiv.org/pdf/1910.02921v1), Problem 3, Sections 2, 11 and 12.
11. NIST Digital Library of Mathematical Functions, [§10.28](https://dlmf.nist.gov/10.28), modified Bessel Wronskian.

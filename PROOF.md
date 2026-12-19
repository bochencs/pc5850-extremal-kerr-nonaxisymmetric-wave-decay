# Exterior decay for the scalar equation on extremal Kerr

## 1. The statement and the plan

**Theorem.** For smooth compactly supported Cauchy data on a spacelike slice crossing the future event horizon of extremal Kerr, the scalar field tends to zero under stationary translation at each fixed point of the open exterior. The assertion holds for general angular dependence.

We use the ordinary Cauchy interpretation of evolution, on the future development of the data. As usual this presupposes that the points under consideration are in the development at late times. There is no boundary datum at the future horizon.

We prove the theorem by obtaining an absolutely integrable frequency representation. There are two different estimates to keep separate. For identifying the inverse with the retarded solution we can fix the azimuthal number and truncate the forcing away from the horizon. For removing both restrictions we need a bound on the **real** axis uniform up to powers of frequency and logarithms. In logarithmic radius the radial potential makes the latter estimate particularly simple.

We use standard elementary analysis, including the spectral theorem on a compact manifold, Sobolev embedding, the Fourier inversion and Riemann–Lebesgue theorems, and the usual local Cauchy theorem, finite propagation and uniqueness for a smooth normally hyperbolic equation. We prove the needed mode, threshold and frequency estimates below.

## 2. Reduction and coordinates

By scaling and reversing azimuth if necessary take mass and spin equal to one. Put
\[
 z=r-1=e^x,\quad \Delta=z^2,\quad \Sigma=r^2+\cos^2\theta,
 \quad h=(r^2+1)/z=e^x+2+2e^{-x}.
\]
Use Boyer–Lindquist coordinates \((t,r,\theta,\varphi)\) for \(r>1\). In these coordinates
\[
 \Sigma\Box=\partial_r(\Delta\partial_r)+\Delta_{S^2}
 -\Delta^{-1}((r^2+1)\partial_t+\partial_\varphi)^2
 +\sin^2\theta\,\partial_t^2+2\partial_t\partial_\varphi .
\]
This follows by expanding the Kerr inverse metric with volume density \(\Sigma\sin\theta\).
Ingoing regular coordinates use \(v=t+r_*\), \(\psi=\varphi-1/z\),
\(r_*=z+2\log z-2/z\). We use a regular time \(\tau=t+p(r)\) equal to \(v-r\) up to an additive constant near the horizon and to \(t\) near infinity. For example take \(p'=\chi(r)(r_*'-1)\) with a smooth cutoff between zero and one, identically one near the horizon and zero for large \(r\), adjusting the harmless additive constant. The squared norm of \(d\tau\), multiplied by \(\Sigma\), is
\(-h^2+\sin^2\theta+\Delta(p')^2<0\), with a strictly negative horizon limit.

We give the reduction to a source explicitly. Cut the solution from zero to itself in a thin spacelike collar of the initial hypersurface, using a smooth function of the collar time, constant near the ends. One may make this transition just **before** the initial slice by local backward evolution. Only a compact part of the collar is needed. Indeed take a relatively compact neighborhood of the support in the slice, with a larger relatively compact neighborhood around it. For sufficiently small collar width all propagated support stays away from the lateral boundary by finite propagation. Work across the horizon in regular coordinates for this construction, extending data smoothly a short way inside if needed. Extend the commutator source by zero beyond the collar and restrict to the exterior. The exterior retarded solution has the prescribed data. To see this, choose the collar so thin that future causal curves from the support of the commutator cannot escape the larger neighborhood through the side of the collar before reaching the initial slice. This is possible by bounded coordinate speeds in the compact regular collar, since its time coordinate has timelike gradient. A curve that crosses the future horizon cannot return to the exterior. A curve that reaches the top slice cannot return to any other point of it by acausality of the Cauchy surface. Thus up to the initial slice all influence of the exterior source is confined to this collar, where the cut solution has zero past data and is the unique forward solution. Outside the indicated part of the slice both data vanish. Uniqueness in the future development now identifies the required evolution. Thus it suffices to treat
\(\Sigma\Box u=F\)
where \(F\) is smooth and compactly supported in \((\tau,r,\theta,\psi)\) up to \(r=1\).

First multiply \(F\) by a smooth radial cutoff zero on \(x<-R-1\) and one on \(x>-R\), between zero and one. Call the result \(F_R\). This is compactly supported also in exterior coordinates. The retarded solutions stabilize on each compact exterior spacetime set as \(R\to∞\). Indeed \(t\) is a time function and the discarded sources have \(t=\tau-p(r)\to+∞\) uniformly. In the open exterior \(t\)-slices are Cauchy. For instance along causal curves completing the square in the angular coordinate gives
\[
 |dr/dt|\le \Delta/\sqrt{(r^2+1)^2-\Delta\sin^2\theta}.
\]
This prevents escape at either radial end in bounded time, and causal coordinate velocities are bounded on compact radial intervals in smooth charts. The retarded solution used above is therefore well defined even for the untruncated source.

For the time transform use \(\widehat f(\omega)=\int e^{i\omega t}f(t)\,dt\), and on the sphere restrict temporarily to the azimuthal space \(e^{im\varphi}\), \(m\in\mathbb Z\). Define
\[
 k=2\omega-m,\quad q=\omega e^x+2\omega+k e^{-x}=\omega h-me^{-x},
 \quad A(\omega)=-\Delta_{S^2}+\tfrac14+\omega^2\sin^2\theta-2m\omega .
\]
Conjugating by \(w=e^{x/2}\widehat u\) gives the formal transformed equation
\[
 (\partial_x^2+q^2-A(\omega))w=f,\qquad f=e^{x/2}\widehat F_R.
 \tag{1}
\]
Indeed \(\partial_r(\Delta\partial_r)=\partial_x^2+\partial_x\). We construct the inverse in Section 6 without presupposing that the solution admits a time transform.
For any angular eigenvalue \(H\) integration against a normalized eigenfunction gives
\[
 H=D+\tfrac14+s\omega^2-2m\omega,\quad
 D=\|\nabla_{S^2}Y\|^2,\quad s=\|\sin\theta\,Y\|^2\in[0,1].
 \tag{2}
\]
This also holds at complex frequency. For real \(\omega\),
\[
 H\ge \tfrac14,\qquad
 H\ge (|m|-|\omega|)^2+\tfrac14\quad\text{if }|m|\ge |\omega|,
 \tag{3}
\]
by writing the azimuthal terms as \((m/\sin\theta-\omega\sin\theta)^2\).

## 3. Outgoing radial solutions and absence of modes

Write \(P=q^2-H\). For now \(\operatorname{Im}\omega\ge0\), \(\omega k\ne0\). Use the two outward variables
\[
 s_+=x+\log|\omega|,\qquad s_-=-x+\log|k|.
\]
At either end \(q=B e^s+2\omega+C e^{-s}\) with \(B\) a unit number of argument \(\arg\omega\) or \(\arg k\), respectively, in \([0,\pi]\), and \(BC=\omega k\). In this section \(s\) without subscript denotes the chosen outward variable. The symbol in (2) will temporarily be denoted by \(s_Y\). Let \(u_+,u_-\) solve \(u''+Pu=0\), outgoing respectively at these two ends. The normalization is
\[
 u=U(1+O(e^{-s})),\qquad U=\exp(-s/2+iB e^s+2i\omega s),
 \quad (u/U)'=O(1).
 \tag{4}
\]
For real frequencies the conserved current \(J_x(u)=\operatorname{Im}(\bar u u')\), with prime in \(x\), is \(\operatorname{sgn}\omega\) at the right and \(-\operatorname{sgn}k\) at the left for the corresponding solution.

Here are details ensuring the asserted normalization and all complex shifts used below. Allow \(B\) in a compact subset of the closed upper half-plane away from zero, with \(\omega,C,H\) bounded and \(\operatorname{Im}\omega\ge0\). The residual \(E=U''/U+P\) is bounded for \(s\ge0\), by cancellation of the two leading powers. Solve for \(a=u/U\) by
\[
 a(s)=1-\int_s^∞ K(s,v) E(v)a(v)\,dv,
 \qquad K(s,v)=U(v)^2\int_s^v U(y)^{-2}\,dy.
\]
Integration by parts using \((e^{-2iBe^y})'=-2iBe^y e^{-2iBe^y}\) gives
\(|K|\le C_0 e^{-v}(1+v-s)\), since both exponential damping ratios have modulus at most one. Also \(|\partial_s K|\le e^{s-v}\). Thus the integral is a contraction far out, gives (4) with derivative, and solves the equation. The solution varies continuously up to the closed parameter boundary and holomorphically in the interior by iteration, then ordinary continuation to finite \(s\). The construction works also with fixed unscaled outward variables \(\pm x\), hence local holomorphy in \(\omega,H\) of the outgoing lines without the absolute values used for normalization.

The solution continues to complex \(s\) since the equation has entire coefficients. On a parallel line shifted by \(i\gamma\), replace \(B,C\) by \(Be^{i\gamma},Ce^{-i\gamma}\) and multiply the normalized solution by \(e^{(-1/2+2i\omega)i\gamma}\), provided the argument of the leading coefficient stays in \([0,\pi]\) throughout. To see this first translate by a real number \(d\), for which the rule follows by change of variable in the integral. Continue in \(d\) by holomorphy in the strip \(0<\arg B+\operatorname{Im}d<\pi\), using continuity for boundary cases, initially taking \(B\) in the interior and then taking limits.

**Nonvanishing.** Let \(W=u_-u_+'-u_-'u_+\). For real \(\omega k>0\) the currents have opposite signs, so \(|W|\ge2\) by expanding one solution in the basis formed by the other and its conjugate. For \(\operatorname{Im}\omega>0\) or real \(\omega k<0\), set
\[
 \beta=(\arg k-\arg\omega)/2,\quad
 \phi=(\arg k+\arg\omega)/2,\quad Q=|\omega|e^x+|k|e^{-x}.
\]
On \(x+i\beta\) one has \(q=2\omega+e^{i\phi}Q\), \(0<\phi<\pi\). Both outgoing conditions become exponentially decreasing at their respective ends. If \(W=0\), integrate the homogeneous equation on this line against the conjugate divided by \(\omega\), and take imaginary parts. The derivative contribution is \((\operatorname{Im}\omega)|u'|^2/|\omega|^2\) and, by (2),
\[
 \operatorname{Im}(P/\omega)=
 (4-s_Y)\operatorname{Im}\omega+4Q\sin\phi
 +\frac{Q^2\operatorname{Im} k}{|\omega k|}
 +\frac{(D+1/4)\operatorname{Im}\omega}{|\omega|^2}>0.
\]
This is impossible for a nonzero solution. The argument applies to every angular eigenvalue.

The scalar outgoing Green kernel of (1) at eigenvalue \(H\) is therefore
\[
 G_H(x,y)=u_-(\min(x,y))u_+(\max(x,y))/W.
 \tag{5}
\]
Its first derivative jumps by one. The kernel is unchanged by rescaling either solution.

## 4. Thresholds for fixed modes

Fix \(m\) and an angular eigenvalue branch near one real threshold \(\omega_0=0\) or \(m/2\). Real eigenvalues at fixed \(m\) are simple. Indeed the angular equation in \(\theta\) has constant weighted Wronskian with weight \(\sin\theta\), vanishing at a pole by smoothness. Hence the branch is analytic nearby, by a small spectral circle and the resolvent Neumann series. Write \(H_0=H(\omega_0)\). We prove, as \(\omega\to\omega_0\) in the closed upper half-plane with the thresholds omitted,
\[
 |W|\ge c>0,\qquad \sup_{x,y\in I}|G_H(x,y)|\le C_I
 \tag{6}
\]
for each compact interval \(I\), using (4). These constants need no uniformity in the angular labels.

We may assume \(m\ge0\) by the symmetry \((m,\omega)\mapsto(-m,-\bar\omega)\) and conjugation. Put \(\delta=|\omega k|\), \(L=-\log\delta\). Pass along any sequence to a subsequence on which \(\phi\to\phi_0\). In computing \(W\) move to the common line \(x+i\beta\) of Section 3. In the outward variables of the two ends, with real parts used as coordinates, the equations on this line are identical, with
\[
 q=2\omega+e^{i\phi}(e^s+\delta e^{-s}).
\]
The normalized solutions are consequently the same function \(U_\delta(s)\), each multiplied by a constant bounded above and away from zero by the shift rule. At the common midpoint \(s_+=s_-=-L/2\), derivatives in \(x\) have opposite signs. Thus
\[
 |W|\asymp 2|U_\delta(-L/2)U_\delta'(-L/2)|.
 \tag{7}
\]

On bounded \(s\)-intervals the normalized solution and derivative converge by Section 3 to those of the outgoing end equation
\[
 U_0''+[(a+B e^s)^2-H_0]U_0=0,\qquad
 a=2\omega_0,\quad B=e^{i\phi_0}.
 \tag{8}
\]
Write \(\nu^2=H_0-a^2\), taking \(\nu\ge0\) or \(\nu=i\eta\) with \(\eta>0\). At \(s\to-∞\) the needed alternatives are
\[
\begin{array}{ll}
 \nu>0:& (U_0,U_0')=e^{-\nu s}((A,-\nu A)+o(1)),\ A\ne0,\\
 \nu=0:& (U_0,U_0')=(A+s s_1,s_1)+o(1),\ s_1\ne0,\\
 \nu=i\eta:& U_0=Ae^{i\eta s}+Ce^{-i\eta s}+o(1),\quad |A|>|C|.
\end{array}
\tag{9}
\]
The oscillatory expansion can be differentiated with error \(o(1)\).

Here is a direct justification. For positive \(\nu\) solve for a decaying solution \(e^{\nu s}(1+O(e^s))\) near \(-∞\) by variation of constants from \(-∞\) with kernel \(\sinh(\nu(s-t))/\nu\). After division by \(e^{\nu s}\) this is a contraction on a sufficiently negative half-line since the perturbation is \(O(e^t)\). Reduction of order gives the second solution with leading term a nonzero multiple of \(e^{-\nu s}\), also for its differentiated asymptotic. For zero or imaginary \(\nu\) the same construction with kernels \(s-t\) and \(\sin(\eta(s-t))/\eta\) and free solutions \(1,s\) and \(e^{\pm i\eta s}\) gives the indicated bases. For the linear solution use weight \(1+|s|\), giving errors \(O((1+|s|)e^s)\) for the function and its derivative.

To see the strict assertions, put \(J=\operatorname{Im}(\bar U_0 U_0')\), so \(J'=-\operatorname{Im}((a+B e^s)^2)|U_0|^2\). If \(a=m>0\), then \(0\le\phi_0\le\pi/2\). At angle zero the current is one. At other angles it tends to zero at the outgoing end and has strictly negative derivative wherever the solution is nonzero. Thus at the negative end the current cannot tend to zero, and in the oscillatory case its limit \(\eta(|A|^2-|C|^2)\) is positive. This rules out the decaying or bounded basis solution in the first two cases. If \(a=0\), only \(\nu>0\) occurs. A decaying solution at the negative end would have zero current there. For \(\sin(2\phi_0)\ne0\) strict monotonicity and zero outgoing current preclude this. For angles zero and \(\pi\) the current is respectively one and minus one. At \(\pi/2\) the potential is strictly negative, so integration by parts excludes decay at both ends. This proves (9), including the simultaneous threshold for \(m=0\).

We record why convergence at a fixed point suffices for matching over the long middle interval. Set \(t=-s\) and on \(0\le t\le L\) write the equation as
\[
 V''-\nu^2 V=E_\delta(t)V,\qquad
 |E_\delta(t)|\le C(e^{-t}+e^{t-L}+e^{-L/2}).
 \tag{10}
\]
Indeed \(|\omega-\omega_0|=O(\delta^{1/2})\) and \(H\) is analytic. This also holds on the original real line for either end, with independent unit phases on the two exponentials. On \([0,L/2]\) the difference from the limiting coefficient tends to zero in the integral norm with weight \((1+t)^2\). This follows by bounding the phase difference on the \(e^{-t}\) term separately and integrating the last two terms in (10).

For positive or imaginary \(\nu\), the free first order propagator over length \(d\ge0\) has norm at most \(C e^{\operatorname{Re}\nu\,d}\). Duhamel's formula, division by that exponential from the initial point and the integral Gronwall inequality give a uniform bound on the normalized solution vector throughout \([0,L]\). Applying the same inequality to the difference from the limiting solution on \([0,L/2]\) gives error \(o(1)e^{\operatorname{Re}\nu\,t}\) there, since the initial vectors converge and the coefficient differences tend to zero in integral norm. For \(\nu=0\) use the free matrix
\(M(t)=\left(\begin{smallmatrix}1&t\\0&1\end{smallmatrix}\right)\).
In the variables \(M(-t)(V,V')^t\) the coefficient norm is bounded by \(C(1+t)^2|E_\delta|\), and the corresponding differences tend to zero in integral norm on the first half. This gives errors \(o(1)(1+t)\) for the value and \(o(1)\) for the derivative on that half. Over the second half use the backwards free coordinates \(M(L-t)(V,V')^t\) instead, whose coefficient bound has \((1+L-t)^2\) in place of \((1+t)^2\). The coordinate change at the midpoint is \(M(L)\). In particular at \(t=L+O(1)\) the vector is \(O(1+L)\). All bounds extend a bounded distance beyond either endpoint by ordinary propagation over bounded intervals.

It now follows from (7)–(10) that \(|W|\) is bounded below by a positive constant times \(e^{\nu L}\), \(1+L\), or \(1\), respectively. In the oscillatory case each factor in (7) is bounded away from zero by the strict modulus inequality. On a compact real interval and for \(x\le y\), the two arguments \(-s_-(x),-s_+(y)\) have sum \(L+x-y\) and each is bounded below. Thus the exponential growth factors in the numerator of (5) are absorbed by the denominator. In the zero-root case \(\omega_0\ne0\), so one argument stays bounded and the other is \(L+O(1)\). These estimates prove (6) along the extracted subsequence, which suffices by contradiction for the uniform assertion.

## 5. A polynomial kernel estimate for all real modes

From now through this section \(\omega\) is real with \(\omega k\ne0\). Put
\[
 N=1+|\omega|+|m|+\sqrt H,\qquad
 B_*=N+|\log|\omega||+|\log|k||.
\]
There are absolute constants \(C,b\) such that
\[
 \sup_{x,y\in\mathbb R}|G_H(x,y)|\le C B_*^b .
 \tag{11}
\]
In particular only logarithmic singularities enter the estimate. Conjugating if necessary take \(\omega>0\).

**Shape and two allowed ends.** For \(k>0\), \(q\) is positive, decreases to a minimum and increases. For \(k<0\), \(q\) increases from negative to positive infinity. Thus \(P=q^2-H\) decreases to one minimum and increases again. If negative somewhere, let \([l,r]\) be the closed interval on which \(P\le0\). Otherwise set \(l=r\) at the minimum. Each exterior part is allowed, with \(P\ge0\) increasing outwards. On each take the outer point \(|q|=100N\). Beyond this point
\[
 P\asymp q^2,\qquad |P'|+|P''|\le C P,\qquad
 c |q|\le |q'|\le C|q|
\]
by \((q')^2=(q-2\omega)^2-4\omega k\) and \(q''=q-2\omega\). Between the outer points both \(\omega e^x\) and \(|k|e^{-x}\) are bounded by \(C N\), using their product \(\omega|k|\) also in the opposite-sign case. The length is at most \(\log(C N^2/|\omega k|)\le C B_*\), and \(|P|\le C N^2\).

For the outgoing wave on its own outer tail,
\[
 |u|\le C P^{-1/4},\qquad |u'|\le C P^{1/4}.
\]
Indeed set \(d\xi=\sqrt P\,d s\) in the outward variable and \(u=P^{-1/4}v\). The oscillator equation in \(\xi\) is \(v_{\xi\xi}+(1+E)v=0\), where
\(E=(P^{-1/4})''/(P^{-1/4}P)\).
The integral of \(|E|\,d\xi\) is at most \(C\int P^{-1/2}ds\le C/N\). By (4) the limiting norm squared \(|v|^2+|v_\xi|^2\) is two. Integrating its differential inequality proves the claim. On the rest of that allowed end the energy \(|u'|^2+P|u|^2\) is nonincreasing inwards since its derivative in \(x\) is \(P'|u|^2\). In particular
\[
 |u_-'(l)|+|u_+'(r)|\le C\sqrt N .
 \tag{12}
\]
On the entire respective allowed ends the values have at most polynomial size in \(B_*\), by integrating the derivative from the outer points through the bounded middle length.

**A uniform Wronskian bound.** For a real transfer matrix \(T\) from \(l\) to \(r\) on solution columns \((u,u')^t\), write
\[
 z=u_-(l),\quad d=u_-'(l),\quad v=u_+(r),\quad h_1=u_+'(r),
 \qquad (Z,D)^t=T(z,d)^t.
\]
The matrix has determinant one. Expand \((Z,D)=a(v,h_1)+b(\bar v,\bar h_1)\). Then
\[
 |b|=|W|/2,\qquad \big||a|^2-|b|^2\big|=1,\qquad
 |a|+|b|\le 1+|W|.
\]
These follow from the two unit absolute currents. In particular
\[
 |T_{21}|=|\operatorname{Im}(\bar d D)|
 \le |d|\,|h_1|(1+|W|).
 \tag{13}
\]

For \(k<0\) one has \(m>2\omega>0\), so \(N\le C\sqrt H\) by (3). The piece \(|q|\le\sqrt H/2\) of the forbidden interval has length at least an absolute positive constant, because \(q'\le C\sqrt H\) there. On this piece \(-P\ge3H/4\). Everywhere on the forbidden interval a forward transfer matrix has nonnegative entries with diagonals at least one, by iterating the integral equation for \(u''=(-P)u\). On the indicated piece compare the solution starting at \((1,0)\) to \(\cosh(\sqrt{3H/4}\,d_0)\) with \(d_0\) distance from the start of the piece. The same nonnegative iteration bounds its derivative below by that of this comparison solution. Multiplication by the other transfer matrices cannot decrease the lower left entry. Thus \(T_{21}\ge c\exp(cN)\) for all sufficiently large \(N\). Equations (12)–(13) give \(|W|\ge1\) in that range, regardless of either logarithm.

For bounded \(N\) only finitely many angular branches enter. Indeed by the minimax principle the eigenvalues indexed by \(\ell\ge |m|\) differ from \(\ell(\ell+1)+1/4\) by at most \(\omega^2+2|m\omega|\). Use (6) near either threshold and continuity and nonvanishing from Section 3 on the remaining compact sets. For \(k>0\) we already have the opposite-current estimate. Hence
\[
 |W|\ge c>0
 \tag{14}
\]
with an absolute constant over the entire real parameter set in question.

**Products in the forbidden interval.** In what follows a polynomial bound means \(C B_*^b\) with absolute constants that may increase. The expansion used for (13) gives
\(\|T\|\le C B_*^b |W|\).
In fact the two input columns \((z,d)^t,(\bar z,\bar d)^t\) form a basis of determinant of modulus two with polynomial entries, and their images are bounded by a polynomial times \(1+|W|\). Apply (14).

For \(l\le x\le y\le r\) put \(T=A_3 A_2 A_1\), with factors for the successive intervals cut by \(x,y\) in order from right to left in this product. Use the maximum entry norm. For any one forward factor \(A\) on a subinterval of length \(D_0\) the maximum of its first row controls \(\|A\|\) up to a polynomial. Indeed each nonnegative column solution is nondecreasing and its final derivative is at most its initial derivative plus \(C N^2 D_0\) times its final value. Similarly the first column controls \(\|A\|\) up to a polynomial. To see this, for the two solution columns with values \(a,b\) one has \((b/a)'=1/a^2\le1\), so \(b\le D_0 a\), and \(b'=(1+a'b)/a\le1+D_0 a'\). Since \((A_2)_{11}\ge1\), nonnegativity gives
\[
 \|A_3\|\,\|A_1\|\le C B_*^b\|T\|
\]
by multiplying a largest first-column entry of \(A_3\) and a largest first-row entry of \(A_1\). The inverse of \(A_3\) has the same norm as \(A_3\). Applying these factors to the endpoint data proves (11) in this case. The same bounds with one factor the identity apply if just one argument is in the forbidden interval and the other in the adjacent allowed end on the correct side. If the arguments are on opposite allowed ends apply (14) directly. Finally for both arguments on the same allowed end expand the other outgoing solution in the local solution and its conjugate. The coefficients have sum of moduli at most \(1+|W|\) as before. This proves (11), including the case of an empty forbidden region.

## 6. Justifying inversion without an integrability hypothesis

In this section only, fix \(m\) and the spatially truncated source \(F_R\) of Section 2. In (1) take the corresponding azimuthal projection of the source. We construct a solution \(w(\omega)\) holomorphic in the upper half-plane on compact radial intervals with values in the square integrable functions of radius \(x\) and angle. It has continuous boundary values at real nonthreshold points given by (5) and the orthogonal angular expansion, and is locally bounded even at the two thresholds, from the closed upper half-plane with the threshold points omitted. Here and below the norm in radius uses \(dx\).

**Angular decomposition on bounded parameter sets.** On any fixed bounded frequency set write \(A=A_0+V\), \(A_0=-\Delta_{S^2}+1/4\), with \(\|V\|\) bounded for fixed \(m\). The unperturbed eigenvalues on the azimuthal space are \((\ell+1/2)^2\), \(\ell\ge|m|\). On circles centered at those numbers of radius \(\ell/2\) for sufficiently large \(\ell\), the Neumann series for the resolvent converges uniformly, and the Riesz projections \(\Pi_\ell\) are analytic of rank one, uniformly bounded. The rank follows by the same argument for \(A_0+tV\), \(0\le t\le1\). Their eigenvalues are within \(\|V\|\) of the unperturbed eigenvalues. The remaining spectrum forms a finite block enclosed by a large circle centered at zero between successive such clusters. For completeness, the projections onto the first blocks tend strongly to the identity. On \(|\lambda|=(n+1)^2\) the resolvent difference is bounded by \(C/\operatorname{dist}(\lambda,\operatorname{spec} A_0)^2\). On the right semicircle the distance is at least \(c(n+n^2|\sin(\arg\lambda)|)\) by the radial gap and imaginary part, and on the left it is at least \((n+1)^2\). Its inverse square integrates against arclength to \(O(1/n)\). Compare with the orthogonal unperturbed projections. These assertions use only the usual contour projection formula, obtained by integrating \((\lambda-A)^{-1}\) around an isolated part of the spectrum. The resolvent is compact by the corresponding property of \(A_0\) and the resolvent identity.

For each simple block use (5) on \(\Pi_\ell f\). In the finite block, for each parameter value enclose the finitely many distinct eigenvalues by small disjoint circles in \(H\) on and inside which \(W\ne0\), possible locally by Section 3 away from the thresholds. Use the sum of
\[
 \frac1{2\pi i}\oint G_H(x,y)(H-A(\omega))^{-1}\,dH
 \tag{15}
\]
integrated against \(f(y)\,dy\). This solves (1) on the block since applying \(\partial_x^2+q^2-A\) gives the delta jump times the projection plus the integral of the holomorphic scalar kernel, which vanishes. This rule is consistent on overlaps by contour deformation and also handles any nontrivial Jordan blocks. It gives a holomorphic inverse applied to the source, continuous down to the real line off the thresholds, at the level of each finite sum. At a threshold all the finite-block eigenvalues are simple, so use their separate analytic branches and the compact kernel bound (6) instead.

**Control of the high angular tail.** Fix a compact interval \(I\) containing the radial support of \(f\) and the observation interval. We prove
\[
 \|w_\ell\|_{I\times S^2}\le C_I\ell^{-2}\|\Pi_\ell f\|
 \tag{16}
\]
for the simple high blocks uniformly on the bounded closed upper parameter set with thresholds omitted. The constants can depend on that set and on \(m\). Choose a smooth contour \(X=x+i\gamma(x)\) coinciding with the real line on \(I\), with \(|\gamma'|\le1/2\), constant at each end, with right value \(\pi/2-\arg\omega\) and left value \(\arg k-\pi/2\). The transitions can lie in a fixed compact enlargement of \(I\), since both displacements are bounded by \(\pi/2\). Continue the homogeneous tails of (5) onto the contour. By Section 3 they decay at the ends, whose leading phases are purely positive imaginary. With \(d=X'\) the equation on the contour is
\[
 (d^{-1}w_\ell')'+d(q(X)^2-H)w_\ell=\Pi_\ell f.
\]
On the fixed compact enlargement \(q(X)\) is bounded. On the straight tails it is \(i b_0\) plus a uniformly bounded term with \(b_0\ge0\), so \(\operatorname{Re}(q(X)^2)\) is bounded above there. Also \(H=(\ell+1/2)^2+O(1)\). Therefore
\[
 \operatorname{Re}(d^{-1})\ge 4/5,\qquad
 \operatorname{Re}\big(d(H-q(X)^2)\big)\ge c\ell^2
\]
for large \(\ell\). Integration by parts against the conjugate on the contour in the real parameter \(x\) proves (16). The estimate depends on no regularity of the choice of contour in frequency. Holomorphy comes from the original kernel formula. Since the projections are uniformly bounded, summation of (16) proves the asserted local properties of \(w\), including boundedness at the thresholds. Passing (1) to the limit is valid distributionally by local square norm convergence and the angular projection convergence.

**A bound at large complex frequencies.** Write \(b=\operatorname{Im}\omega>0\). For \(|\omega|\ge 2|m|+1\),
\[
 \|w\|_{\mathbb R\times S^2}\le \frac{C}{b|\omega|}\|f\|_{\mathbb R\times S^2}.
 \tag{17}
\]
Indeed first take the finite sums up to a high angular circle. They have decaying tails with derivatives by (4) and (15), including for complex angular eigenvalues. Integrate (1) against the conjugate divided by \(\omega\) on the real radial line and take imaginary parts. The left side becomes
\[
 b\int\left[\frac{|\partial_x w|^2+|\nabla_{S^2}w|^2}{|\omega|^2}
 +\left(h^2-\sin^2\theta+\frac{1/4-m^2e^{-2x}}{|\omega|^2}\right)|w|^2\right].
\]
Since \(h\ge 2+2e^{-x}\), this dominates \(c b\|w\|^2\). Use Cauchy–Schwarz on the projected right side. At each fixed frequency the projected sources converge in the global norm, and the solutions converge locally. Taking the estimate first on arbitrary compact intervals then exhausting the line proves (17).

**Causality and the boundary value.** For \(b>2|m|+1\) define
\[
 U(t)=\frac1{2\pi}\int_{\mathbb R+i b}e^{-i\omega t}w(\omega)\,d\omega .
 \tag{18}
\]
If the source is supported at \(t\ge t_0\), integrations by parts in time give
\(\|f\|\le C_j e^{-b t_0}|\omega|^{-j}\) for every integer \(j\ge0\) and \(b\ge0\), away from zero. The constants here may depend on \(R,m\). Thus (17) makes (18) convergent, independent of the choice of large \(b\) by contour deformation, and zero for \(t<t_0\) by sending \(b\) to infinity. It solves the conjugated equation by (1) and Fourier inversion, in distributions. Consequently \(e^{-x/2}U\) is precisely the projected retarded solution. For instance uniqueness for past-vanishing distributions follows by pairing against an advanced solution for any compact test function and cutting that solution off below \(t_0\). Its support above the cutoff lies in a compact set by the causal speed bound in Section 2. Angular projection commutes with the equation.

To move (18) to the real line one cannot simply integrate the factor \(1/b\) down the vertical sides. Use a rectangle with vertical sides \(\operatorname{Re}\omega=\pm A_1\), upper edge at the fixed height in (18) and lower edge at height \(\epsilon>0\), inserting the entire multiplier
\[
 \left(1-\omega^2/A_1^2\right)^2 .
\]
First send \(\epsilon\downarrow0\) for fixed sufficiently large \(A_1\). Local boundedness including at the thresholds and boundary continuity elsewhere give the lower edge by dominated convergence on every compact radial interval. On either vertical side at height \(y\), the multiplier is \(O(y^2/A_1^2)\), so (17) and rapid decrease of the source make those integrals tend to zero as \(A_1\to∞\). The top tends to (18). The real integral is absolutely convergent locally in radius by (11) and the smooth source estimates given next. Dominated convergence therefore removes the multiplier on the bottom as well. We obtain the real-frequency formula for the actual evolution with no assumption on its late-time behavior.

## 7. Summation and passage to the horizon

For real frequency use an orthonormal angular eigenbasis \(Y_{m\ell}(\omega)\) on the full sphere, one eigenvector for each \(\ell\ge|m|\) in each azimuthal space. Write \(H_{m\ell}\) for its eigenvalue. Local continuous choices suffice, since all summands are invariant under change of phase. In this section write \(f_R=e^{x/2}\widehat F_R\) with all azimuthal spaces included. For every integer \(j\ge0\) there is a constant independent of \(R\) such that
\[
 |\langle Y_{m\ell}, f_R(\omega,x)\rangle_{S^2}|
 \le C_j\,\mathbf1_{x\le X_0} e^{x/2}
 (1+\ell+|\omega|)^{-j}.
 \tag{19}
\]
Here \(X_0\) bounds the support above in \(x\). Indeed \(\widehat F_R\) is, up to the radial cutoff, the regular-time transform multiplied by \(e^{-i\omega p(r)}\) and rotated on the sphere. All angular Sobolev norms are thus rapidly decreasing in real frequency uniformly in \(x\), by smoothness up to the horizon and integration by parts in regular time. In the range \(\ell\le 10(1+|\omega|)\) this suffices. Outside it minimax gives \(H_{m\ell}\ge c(1+\ell)^2\). Apply powers of \(A(\omega)\) to the full angular source, interpreting \(m\) there as \(-i\partial_\varphi\), and integrate by parts against the eigenfunction. Each fixed power costs at most polynomial frequency times finitely many angular derivatives, proving (19).

Also \(N\le C(1+\ell+|\omega|)\) by minimax, and
\[
 \|Y_{m\ell}\|_{\sup}\le C(1+\ell+|\omega|)^2
\]
by the angular equation and the sphere Sobolev inequality of order two. Equations (11) and (19) give absolute convergence of
\[
 \frac{e^{-x/2}}{2\pi}\int_{\mathbb R}e^{-i\omega t}
 \sum_{m\in\mathbb Z}\sum_{\ell\ge|m|}
 Y_{m\ell}(\omega,\theta,\varphi)
 \int_{\mathbb R}G_{H_{m\ell}}(x,y)
 \langle Y_{m\ell}, f_R(\omega,y)\rangle\,dy\,d\omega .
 \tag{20}
\]
The majorant is uniform in \(R\), in \(t\), and on compact exterior spatial sets. To check it explicitly, \(e^{y/2}\) is integrable up to \(X_0\). Absorb positive logarithms of the magnitudes in (11) into powers of \(1+\ell+|\omega|\). Any fixed power of the remaining absolute logarithms has bounded integral on every unit frequency interval uniformly in the two centers \(0,m/2\), by translation and the integral of \(|\log u|^b\) on \((0,1)\). Sum the rapidly decreasing powers over those intervals and the \(2\ell+1\) available azimuthal values for each \(\ell\).

In particular the fixed-azimuthal real inversion of Section 6 holds, and (20) is continuous in the spacetime point by dominated convergence. Its angular projections in azimuth coincide with the corresponding retarded solution projections by that section, whence equality everywhere by completeness and continuity. As \(R\to∞\) the left-hand solution stabilizes locally by Section 2 and dominated convergence replaces the cutoff source in (20) by the original one. At every fixed exterior point we have thus represented the field for late times as the inverse transform of an absolutely integrable function. The Riemann–Lebesgue theorem proves decay along the stationary translations, including points of the ergoregion. \(\square\)

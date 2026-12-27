# Polynomial invariants and convergence of spectral gradient flow in matrix factorization

Kangsu Kim | ORCID 0009-0003-3133-8151 | KΛRMA Research | KARMA082@proton.me

**Abstract.** Factor $AB\approx Y$ with hidden width $r$ under the loss $\tfrac12\|AB-Y\|^2$, and let each factor follow its own gradient with every singular value $s$ replaced by $s/\sqrt{s^2+\beta}$. We prove that for fixed $\beta>0$ this spectral gradient flow stays bounded and converges to a single critical point from every initialization, and that the limit is a global minimizer for Lebesgue almost every initialization. This answers the question of boundedness for arbitrary initializations left unresolved by Kang, Yun, Shin, Cho and Yun [1] and removes the divergent alternative from their Theorem 5.4. We also prove their conjecture that the flow has only constant polynomial invariants. For every fixed target $Y$ of size $m$ by $n$ there is no nonconstant one when $r<m+n$, which contains their range $r\le\min(m,n)$. When $r\ge m+n$, the maximal minors of the stacked matrix with blocks $A$ and $B^\top$ generate all of them. The classification also holds for the exact polar factor, on the region where both gradients have maximal rank, and for every continuous spectral map with a finite positive limit at infinity. The boundedness proof controls the change of $A^\top A-BB^\top$ by the decrease of the loss.

## 1. Model and statements

Fix positive integers $m,n,r$ and any $Y\in\mathbb R^{m\times n}$. Put $N=m+n$, $\kappa=\min(m,n,r)$ and use the Frobenius norm and inner product throughout. Write

$$
A\in\mathbb R^{m\times r},\quad B\in\mathbb R^{r\times n},\quad Z=\begin{pmatrix}A\\ B^\top\end{pmatrix},\quad E=AB-Y,\quad L=\tfrac12\|E\|^2.
$$

Set $G=EB^\top$, $H=A^\top E$ and consider $\dot A=-S(G)$, $\dot B=-S(H)$. For a compact singular value decomposition $X=U\operatorname{diag}(s_i)V^\top$ retaining only positive values, the matrix map $S$ replaces $s_i$ by $\phi(s_i)$ and sends the zero matrix to zero. The smoothed map $T_\beta$ uses $\phi(s)=s/\sqrt{s^2+\beta}$. Both factors use the same rule.

$P_A$ and $P_B$ denote the matrices of partial derivatives of $P$ with respect to the entries of $A$ and $B$.

**Theorem 1 (a).** Fix $\beta>0$ and let $S=T_\beta$. The algebra of real polynomials $P$ satisfying the identity

$$
\langle P_A,S(G)\rangle+\langle P_B,S(H)\rangle=0
$$

is $\mathbb R[\det Z_J: J\subseteq\{1,\ldots,r\},\ |J|=N]$, where $Z_J$ is the submatrix of $Z$ with columns $J$ in increasing order, and the algebra is $\mathbb R$ when $r<N$. Thus a nonconstant integral exists exactly for $r\ge N$. Here the identity is imposed everywhere.

**Theorem 2.** For fixed $\beta>0$ the smoothed flow exists uniquely for all forward time and stays bounded, and from every initialization it converges to a single critical point of $L$, which may depend on the initialization. For Lebesgue almost every pair of factors the limit is a global minimizer. This holds at all widths.

---

**Theorem 1 (b).** Let $S=T$, the compact polar map that replaces each positive singular value by $1$. The same algebra description holds when the identity is imposed on the common rank-$\kappa$ locus of $G,H$.

**Theorem 1 (c).** Let $S$ be induced by a continuous $\phi:[0,\infty)\to\mathbb R$ with $\phi(0)=0$ and a finite limit $c>0$ at infinity. No sign or monotonicity is assumed. The same algebra description holds with the identity imposed everywhere.

One polynomial must work throughout the stated domain. For $T$ and $m=n=r=1$, with $A=a$ and $B=b$, $a-b$ is constant along solutions while $a,b>0$, but not where $ab<0$.

The map $S$ is continuous on the stated domain. For $T$ this is the continuity at fixed rank shown in Section 2.2, and for continuous $\phi$ with $\phi(0)=0$ it follows by applying the odd extension of $\phi$ to the symmetric matrix with off-diagonal blocks $X$ and $X^\top$. Peano's theorem gives a local solution through every point, so by the chain rule the identity is equivalent to conservation along every local solution there.

**Questions addressed.** Kang et al. [1, p. 7] leave boundedness for arbitrary initializations at fixed $\beta>0$ unresolved and conjecture that the flow has only constant polynomial invariants, in their range $r\le\min(m,n)$. They list global convergence without regularization as open [1, p. 10]. Theorem 2 gives it for every fixed $\beta>0$ and almost every initialization. Their Propositions D.8 and D.9 treat scalar factors. Theorem 1 resolves the conjecture in that range and identifies where it stops holding. Theorem 2 removes the divergent alternative in their convergence results.

## 2. Proof of Theorem 1

### 2.1. The conserved determinants

For each matrix $X$, $S(X)=L_X X$, with $L_X$ acting by $\phi(s)/s$ on the left singular spaces and by zero on their orthogonal complement. This formula works for $T$ as well. Transposition commutes with $S$. Hence $S(G)=L_G E B^\top$ and $S(H)^\top=S(H^\top)=L_{H^\top}E^\top A$. The stacked velocity is

$$
\dot Z=KZ,\qquad K=\begin{pmatrix}0&-L_G E\\-L_{H^\top} E^\top&0\end{pmatrix}.
$$

Row multilinearity gives $(\det Z_J)'=\operatorname{tr}(K)\det Z_J=0$, including singular submatrices. By the Leibniz rule every polynomial in the $\det Z_J$ satisfies the identity at every pair, which proves one inclusion without using the limit at infinity.

### 2.2. Simultaneous dilation and the spectral gap

Suppose $P$ has positive degree $d$ and highest homogeneous part $Q$. Fix a pair with $\operatorname{rank}(AB)=\kappa$. Such pairs form a dense open set since a leading identity block of size $\kappa$ is attainable. At $(tA,tB)$ the gradients divided by $t^3$ are

$$
X_t=ABB^\top-t^{-2}YB^\top,\qquad V_t=A^\top AB-t^{-2}A^\top Y.
$$

Both limits have rank $\kappa$ since $\operatorname{im}(BB^\top)=\operatorname{im}B$ and $\ker(A^\top A)=\ker A$. For every $t>0$ each matrix has rank at most $\kappa$ by its factorization. Nonzero minors persist for large $t$, so both ranks are then exactly $\kappa$. This also proves that the common maximal gradient rank locus is nonempty and dense, by polynomiality of the minors.

---

By continuity of singular values, the $\kappa$ positive values in each normalized matrix are bounded below by a common $\delta>0$ for large $t$. Every remaining value is exactly zero. The polar factor is continuous at fixed rank, as follows by taking convergent subsequences of orthonormal frames and using uniqueness of the compact polar factor. It is locally smooth on this locus, for example by using the inverse square root on the separated positive spectrum and zero near the origin. For $s\ge\delta$,

$$
0\le 1-\frac{s}{\sqrt{s^2+\beta/t^6}}\le\frac{\beta}{2\delta^2t^6}.
$$

For general $\phi$ the error in each singular value is bounded by $\sup_{u\ge t^3\delta}|\phi(u)-c|$, so the Frobenius error is at most $\sqrt{\kappa}$ times this supremum, which tends to zero. Thus $S(t^3 X_t)\to cT(ABB^\top)$ and similarly for $V_t$, taking $c=1$ for $T$. Divide the identity by $ct^{d-1}$ and pass to the limit to obtain

$$
\langle Q_A,T(ABB^\top)\rangle+\langle Q_B,T(A^\top AB)\rangle=0. \tag{1}
$$

**Why the rank hypothesis matters.** Take $m=n=2,r=3$, rows $e_1^\top,0$ for $A$, columns $e_1,e_2$ for $B$ and $Y=\operatorname{diag}(0,-1)$. Then $\operatorname{rank}(AB)=1$ and the first block of $X_t$ is $\operatorname{diag}(1,t^{-2})$. The second diagonal entry after applying $T_\beta$ to $t^3X_t$ tends to one, as does the exact polar entry. The polar factor of the limit has zero there.

### 2.3. Separating the two partial derivatives

Replace $B$ by $sB$ in (1) for $s\ne0$. Keep the original polar factors in the two pairings and evaluate the partial derivatives at $(A,sB)$, calling the resulting polynomials in $s$ respectively $f,g$. In particular $Q_B$ is differentiated before evaluation. The polar inputs scale by $s^2$ and $s$. Hence $f+g$ vanishes on the positive half-line and $f-g$ on the negative half-line. Each identity extends to all $s$, so $f(1)=g(1)=0$.

### 2.4. From polar directions to every shear

First fix $B$ of rank $b=\min(r,n)$. Write $U=\operatorname{im}B$, let $\Pi$ project orthogonally onto $U$, and put $F=BB^\top$, $A_1=A\Pi$, $A_2=A(I-\Pi)$. Although $F$ may be singular, its restriction to $U$ is positive definite since $x^\top Fx=\|B^\top x\|^2$. With $A_2$ fixed, $X=A_1F$ ranges freely over matrices with rows in $U$, and $A_1=XF^+$, using the inverse on $U$ extended by zero. The largest possible rank here is $\min(m,b)=\kappa$.

Choose orthonormal frames of length $\kappa$ in $\mathbb R^m$ and $U$ and set $X=\sum_i x_i u_i v_i^\top$. On the open orthant with signs $\epsilon_i$ the separated first identity reads

$$
\sum_i\epsilon_i u_i^\top Q_A(XF^++A_2,B)v_i=0.
$$

---

With the frames, $B$ and $A_2$ fixed, each $u_i^\top Q_A(XF^++A_2,B)v_i$ is a polynomial in $x$, so each identity extends from its orthant to all real $x$. Subtract identities differing in a single sign. Every coefficient of $\epsilon_i$ vanishes. Weight by $x_i$ and sum. Every $X$ with rows in $U$ has such a decomposition, allowing zero and repeated singular values. We obtain $\langle Q_A,AF\rangle=0$ for every $A$.

Along $A_2+A_1\exp(-\tau F)$ the derivative of $Q$ is therefore zero. Sending $\tau$ to infinity gives $Q(A,B)=Q(A_2,B)$. Adding $MB^\top$ leaves $A_2$ unchanged. We have proved

$$
Q(A+MB^\top,B)=Q(A,B)\qquad(M\in\mathbb R^{m\times n}).
$$

Only now extend to all $B$ by polynomiality and density. Starting directly at $\operatorname{rank}B<\kappa$ would give no usable $A$ in (1). Interchanging $A$ and $B^\top$ in the second identity gives the opposite shears $B^\top\mapsto B^\top+DA$ for arbitrary $D\in\mathbb R^{n\times m}$.

### 2.5. The group and the real coefficient field

The shears contain every cross-block transvection $I+tE_{ij}$, with $E_{ij}$ the matrix units of size $N$ (not the residual $E$). For distinct $i,j$ in one block choose $l$ in the other. The commutator of $I+tE_{il}$ and $I+E_{lj}$ gives $I+tE_{ij}$. These generate $\mathrm{SL}_N$ over $\mathbb{R}$ or $\mathbb{C}$ by elimination. Indeed $w(a)=(I+aE_{ij})(I-a^{-1}E_{ji})(I+aE_{ij})$ effects a signed scaled interchange and $w(a)w(-1)$ scales the two rows by $a,a^{-1}$.

For $r<N$, the real group is transitive on full column frames. Extend two such frames to bases and scale one spare column to match determinants. The change of basis has determinant one. Thus $Q$ is constant on a dense set and hence everywhere, contradicting its positive degree.

For $r\ge N$ each transvection identity is polynomial in the parameter and all entries of $Z$. It therefore holds over $\mathbb C$. Apply the first fundamental theorem for $\mathrm{SL}_N$ [2, Theorem 3.2.1] to the $r\times N$ matrix $Z^\top$, on which $\mathrm{SL}_N(\mathbb C)$ acts from the right. This expresses $Q$ as a polynomial in the indicated determinants. Averaging the coefficients with their conjugates gives a real expression. Section 2.1 makes $Q$ itself a first integral. Then $P-Q$ satisfies the same identity on the same domain and has smaller degree, so induction on degree finishes the proof. Taking the first $N$ columns equal to $I_N$ or zero proves nonconstancy at every width above or at the threshold. This proves Theorem 1.

---

## 3. Elementary proofs at low width

These arguments cover $r\le\min(m,n)$. Section 3.2 uses (1). Section 3.3 does not.

### 3.1. Scalar factors

For $m=n=r=1$ write $A=a$, $B=b$, $Y=\sigma$, $z=ab-\sigma$, $U=a^2z^2+\beta$, $V=b^2z^2+\beta$. For $\beta>0$, cancellation off $z=0$ and squaring give the polynomial identity

$$
P_a^2 b^2 U=P_b^2 a^2 V.
$$

As a quadratic in $b$, $U$ is primitive over $\mathbb R[a]$ with discriminant $-4a^4\beta$, a nonsquare in $\mathbb R(a)$. Hence it is irreducible, and similarly for $V$. A common divisor divides $b^2U-a^2V=\beta(b^2-a^2)$, yet neither substitution $b=\pm a$ kills $U$ identically. Nonzero partial derivatives would give opposite parities for the exponent of $U$. If either derivative vanishes then both do. This recovers [1, Proposition D.8], also for $\sigma=0$. For $T$ the regions of equal and opposite signs of $a,b$ give $P_a+P_b=0$ and $P_a-P_b=0$ as polynomial identities, recovering D.9.

### 3.2. A degree argument for both maps

Let $r\le\min(m,n)$. The sign argument of Section 2.4 says that for a polynomial matrix $W(X)$, orthogonality to $T(X)$ on the full-rank locus implies orthogonality to $X$ everywhere. Split $Q=\sum_{k=0}^d Q_k$ by degree $k$ in $B$. For full-rank factors the product has rank $r$. In (1) at $(A,sB)$ compare constant terms on both half-lines and add. Choosing $BB^\top=I_r$ gives $\langle (Q_0)_A,T(A)\rangle=0$. The sign argument and Euler's identity give $d\cdot Q_0=0$, hence $Q_0=0$.

If all lower terms vanish, the coefficient of $s^{k-1}$ for $s>0$ is $\langle (Q_k)_B,T(CB)\rangle=0$, with $C=A^\top A$ positive definite. Apply the argument to $X=CB$ using $B=C^{-1}X$. Thus

$$
D_C Q_k=\langle (Q_k)_B,CB\rangle=0.
$$

In an eigenbasis of $C$ this operator is diagonal on monomials in $B$, with eigenvalues $\sum_{ij}\lambda_i b_{ij}>0$ for exponent arrays of total degree $k>0$. Thus $Q_k=0$ for full-rank $A$ and by density everywhere. Induction contradicts $Q\ne0$.

---

### 3.3. An independent algebraic argument for positive smoothing

Keep $r\le\min(m,n)$ and $\beta>0$. The relative scaling $(tA,B/t)$ preserves $E$ and sends $(G,H)$ to $(G/t,tH)$. At a full gradient rank pair, group repeated singular values as $G=\sum_s sU_s$, $H=\sum_u uV_u$, where each block sums the corresponding singular outer products. For $t>0$, evaluating derivatives at the scaled pair gives

$$
\sum_s\frac{s\langle P_A,U_s\rangle}{\sqrt{s^2+\beta t^2}}+
\sum_u\frac{tu\langle P_B,V_u\rangle}{\sqrt{\beta+u^2 t^2}}=0.
$$

Assume $su\ne\beta$ across groups. The excluded set lies in the zero locus of $\det((G^\top G)\otimes(HH^\top)-\beta^2 I)$, nonzero at the origin. The denominator squares are pairwise nonassociate irreducible quadratics in $\mathbb R[t]$. Every nonempty subproduct has an odd prime valuation, hence is a nonsquare in $\mathbb R(t)$.

Consequently the square roots admit independent sign changes. Indeed, inductively the products of earlier roots form a basis with distinct sign characters. A new root in that field would be a simultaneous eigenvector since its square is fixed. It would be a rational multiple of a single basis product, contradicting the nonsquare property. Thus the degree doubles and every earlier sign change extends fixing the new root. Use positive analytic germs near one inside the field of meromorphic germs to realize the displayed identity in this extension.

Flip each sign separately and subtract. Evaluating at one and summing with singular-value weights gives $\langle P_A,G\rangle=\langle P_B,H\rangle=0$, everywhere by polynomiality. For full-row-rank $B$ translate by $A_*=YB^\top(BB^\top)^{-1}$. Then $G=(A-A_*)BB^\top$. Positive weighted degrees as in Section 3.2 eliminate dependence on $A$. For full-column-rank $A$ translate by $B_*=(A^\top A)^{-1}A^\top Y$ to eliminate dependence on $B$. Both conclusions extend by density.

## 4. Proof of Theorem 2: boundedness

Let $h=\sqrt\beta>0$, $R(M)=M/h-T_\beta(M)$ and $w(M)=\langle M,T_\beta(M)\rangle$. The vector field is smooth by the positive definite inverse square root formula. Both speeds are at most $\sqrt r$, so a solution stays bounded on every bounded time interval and exists uniquely for all real $t$. For forward time this is the argument in the proof of [1, Proposition D.3]. For a singular value $s$ and $q=\sqrt{s^2+h^2}$,

$$
0\le s/h-s/q=\frac{s^2}{h q}\frac{s}{q+h}\le\frac{s^2}{h q}.
$$

The Euclidean norm of the remainder singular values is at most their sum. Thus $\|R(M)\|\le w(M)/h$ and $-\dot L=w(G)+w(H)$. Write $C=A^\top A$, $F=BB^\top$, $D=C-F$ and $\mathcal N^2=\|A\|^2+\|B\|^2$. Since $A^\top G=HB^\top$, the linear parts cancel in

$$
\dot D=A^\top R(G)+R(G)^\top A-R(H)B^\top-BR(H)^\top.
$$

---

The triangle inequality and submultiplicativity therefore give

$$
\|\dot D\|\le\frac{2\mathcal N}{h}(-\dot L). \tag{2}
$$

Let $M_t=\max_{0\le v\le t}\mathcal N(v)$ and $K_0=\|Y\|+\sqrt{2L(0)}$. For $0\le v\le t$, loss monotonicity and integration of (2) give

$$
\|A(v)B(v)\|\le K_0,\qquad \|D(v)\|\le\|D(0)\|+2M_t L(0)/h.
$$

Expanding the squares gives $\|C+F\|^2=\|D\|^2+4\|AB\|^2$ since $\operatorname{tr}(CF)=\|AB\|^2$. Consequently $\mathcal N^2=\operatorname{tr}(C+F)\le\sqrt r(\|D\|+2K_0)$. Evaluate at a maximizer to obtain

$$
M_t^2\le a+bM_t,\qquad a=\sqrt r(\|D(0)\|+2K_0),\qquad b=2\sqrt r L(0)/h.
$$

In particular $M_t\le(b+\sqrt{b^2+4a})/2$ uniformly in time. Equation (2) also gives finite total variation of $D$. This argument needs neither coercivity nor a polynomial conservation law. For fixed initial data with $L(0)>0$ the bound tends to infinity as $\beta$ decreases to zero.

## 5. Proof of Theorem 2: convergence

### 5.1. Convergence to a single point

In the width range of [1], Section 4 excludes the divergence in Proposition 5.3 and Theorem 5.4 of [1]. Here are the analytic details for arbitrary width. Write $x=(A,B)$ with the product Euclidean norm. Along a bounded trajectory choose $Q_*>0$ bounding all $\sqrt{s^2+\beta}$ for gradient singular values. Then

$$
-\dot L\ge\|\nabla L\|^2/Q_*,\qquad
\|\dot x\|\le\|\nabla L\|/h.
$$

The loss decreases to some $\ell\ge0$. Integrability of the squared gradient and compactness yield a subsequence at times tending to infinity converging to a critical point $x_*$ at level $\ell$. If the loss reaches $\ell$ at finite time the trajectory is stationary thereafter. Otherwise the analytic gradient inequality of Łojasiewicz (see [1, Lemma D.6], and [1, Proposition D.7] for the same trapping argument) gives $\|\nabla L\|\ge c(L-\ell)^{1-\theta}$ on a ball about $x_*$, for $c>0$ and $0<\theta<1$. On every interval inside that ball,

$$
-\frac{d}{dt}(L-\ell)^\theta\ge \theta c h\,\|\dot x\|/Q_*.
$$

Enter the half-radius ball along the subsequence when $Q_*(L-\ell)^\theta/(\theta c h)$ is less than half the radius. The length bound prevents exit and yields a Cauchy tail. The limit is $x_*$.

---

### 5.2. Critical points for arbitrary targets

We give a direct proof of the dichotomy stated in [1, Proposition D.11], due to Bah et al. [9]: every critical point is a global minimizer or a strict saddle, that is, a critical point whose Hessian has a negative eigenvalue. At a critical point $EB^\top=A^\top E=0$. If $E=0$ the minimum is attained. Otherwise choose a positive singular value $\mu$ of $-E$ with unit singular vectors $a,v$. The Hessian in direction $(\Delta_A,\Delta_B)$ has quadratic form $\|\Delta_A B+A\Delta_B\|^2+2\langle E,\Delta_A\Delta_B\rangle$.

If $Az=0$ for a unit vector $z$, take $\Delta_A=\delta a z^\top$, $\Delta_B=zv^\top$. The value $\delta^2\|B^\top z\|^2-2\delta\mu$ is negative for small $\delta>0$. Transpose if $B^\top$ has a kernel. If $r>\min(m,n)$, then $A$ or $B^\top$ has a nonzero kernel, so every critical point with $E\ne0$ is a strict saddle.

Otherwise both factors have rank $r$. The terms $AB$ and $-E$ in $Y=AB+(-E)$ have mutually orthogonal column spaces and mutually orthogonal row spaces. Their positive singular values combine by disjoint singular frames. Call the $r$ positive singular values of $AB$ retained and those of $-E$ omitted. If no omitted value exceeds a retained one, $AB$ is optimal, since every product $W$ of width $r$ satisfies $\|Y-W\|^2\ge\|Y\|^2-\|\Pi Y\|^2$ with $\Pi$ the orthogonal projection onto the column space of $W$. Indeed projecting $Y$ onto any column space of dimension at most $r$ captures at most the sum of its largest $r$ squared singular values, by weighting each squared value by the squared projection length of its left vector. These weights lie in $[0,1]$ and sum to at most $r$.

Otherwise let $\mu$ be an omitted value larger than a retained $\lambda$, let $a,v$ now be unit singular vectors of $-E$ for this $\mu$, and let $a_0,v_0$ be unit singular vectors of $AB$ for $\lambda$. Then $a\perp a_0$ and $v\perp v_0$. Since $a_0\in\operatorname{im} A$ and $v_0\in\operatorname{im} B^\top$, there are unique $z,w$ with $Az=a_0$ and $B^\top w=v_0$. From $ABv_0=\lambda a_0$ and injectivity, $Bv_0=\lambda z$, hence $w^\top z=1/\lambda$. Now $\Delta_A=aw^\top$, $\Delta_B=zv^\top$ give value $2-2\mu/\lambda<0$. This proves the dichotomy even with ties and zero singular values.

### 5.3. Almost every initialization

Apply the avoidance argument of [1, Theorem D.13]. The time-one map is a smooth diffeomorphism with locally Lipschitz derivative by global smooth flow in both time directions. At a critical point the vector field has derivative $-\nabla^2 L/h$ because $DT_\beta(0)$ is division by $h$. The time-one derivative is therefore the symmetric exponential $\exp(-\nabla^2 L/h)$, having an eigenvalue larger than one at each strict saddle. Proposition D.12 of [1] (Cheridito, Jentzen and Rossmannek [7, Proposition 2.5]) applies with $U=V$ equal to the whole factor space and $S$ the set of all strict saddles. The initial points whose iterates converge to a point of $S$ form a null set, and $S$ need not be discrete.

Continuous convergence implies convergence at integer times, so the initializations whose limit is a strict saddle form a null set. By Section 5.1 every trajectory converges to a critical point, and by Section 5.2 every critical point is a global minimizer or a strict saddle. This proves Theorem 2.

When $Y\ne0$ the origin is stationary and fitting just one nonzero entry gives smaller loss. Thus global optimality for every initialization is false. The null-set conclusion in the full factor space gives no probability guarantee for a distribution supported on $A(0)=0$.

---

## 6. Relation to earlier work

**Scalar input.** Li and Zeng [3, Theorem 1] prove for $m=1$, fixed $Y$ and $\beta>0$ that no nonconstant polynomial first integral exists for $r\le n$ and one exists exactly for $r\ge n+1$. They conserve maximal minors, separate true gradients by relative scaling in Section 3.1, and use lower shears and determinants in Sections 3.2 and 3.3. Transposition covers $n=1$. Section 3.3 here uses the same scaling with a radical argument. The proof at all widths in Section 2 separates the polar terms of the leading polynomial after simultaneous dilation.

**Accompanying source.** The scope of the Theory-Notes artifact [3] extends beyond the paper. In its SpecGFAudit directory, CompactAllWidthsSL2.lean and RegularizedScalarShears.lean give the equivalence to $\mathrm{SL}_2$ invariance at every width for $m=n=1$ for the compact and smoothed maps respectively (`compact_integral_iff_SL2` and `reg_integral_iff_SL2`). The scalar-target algebra already follows from their equivalence and [2].

CompactTwoColumnRing.lean and RegularizedScalarShears.lean give the determinant ring at $r=2$ (`two_latent_integral_iff_det` and `reg_two_column_iff_det`).

RectangularLowerShears.lean and RectangularSharpThreshold.lean address the rectangular scalar-input shears and threshold (`arbitrary_lower_shears` and `actual_nonconstant_exists_iff`).

**Aligned and scalar dynamics.** Rhee, Simon and Karkada [4] identify the conserved difference $\sqrt{P^\top P}-\sqrt{QQ^\top}$ after alignment, writing the product here as $PQ$ (their second factor is transposed). In their scalar-target positive-residual regime, Section 4.2, equations (26) and (27), for their factor vectors $p$ and $q$ in $\mathbb{R}^r$, the angular momentum satisfies

$$
L^2=\|p\|^2\|q\|^2-(p^\top q)^2=\sum_{i<j}(p_iq_j-p_jq_i)^2.
$$

Here $L$ denotes their angular momentum, unrelated to our loss. The last equality is the Gram determinant expansion. Equation (26) makes each derivative proportional to the opposite vector, so every displayed minor is conserved even without the balanced initialization used for their radial expression.

**General dimensions.** Marcotte, Gribonval and Peyré [5, Section 4.1] use stacked factors and Lie algebras to count Gram laws for ordinary gradient flow. Their broader framework [6, Definition 2.19] treats data-independent metrics, with the Euclidean case in Example 2.20. The multiplier $(GG^\top+\beta I)^{-1/2}$ here depends on the target. Liu et al. [8] use coercivity for sublevel bounds in smoothed matrix-polar flows. In our factor variables the loss stays fixed along $(tA,B/t)$. Section 4 instead integrates the Gram variation.

For discrete simplified Muon, Ma, Huang, Chi and Chen [10] prove linear convergence in matrix factorization from prescribed initializations.

The additional conclusions here include the general matrix case $\min(m,n)\ge2$, the whole algebra above the rectangular scalar-input threshold, the compact polar classification beyond $m=n=1$ and the common extension to saturating maps. The boundedness estimate removes the extra hypothesis for smoothed convergence from arbitrary initializations.

---

## 7. Finite checks and scope

Run `verify.py` with Python 3.10 or later. The option `--force-fail` introduces errors throughout the checks. The kernel calculation first keeps equal row degrees by diagonal determinant-one scaling. It then applies the operators $\sum_l Z_{jl}\partial_{Z_{il}}$ for adjacent rows in both directions. Their vanishing is equivalent to invariance under the corresponding one-parameter groups by differentiation along each orbit. Commutators give all other transvections. Fraction-free elimination gives the dimensions through degree $d$, including constants.

| m | n | r | d | Dimension |
|---|---|---|---|---|
| 2 | 2 | 3 | 5 | 1 |
| 1 | 3 | 3 | 5 | 1 |
| 2 | 3 | 3 | 4 | 1 |
| 2 | 3 | 4 | 3 | 1 |
| 1 | 1 | 2 | 8 | 5 |
| 1 | 1 | 3 | 6 | 20 |
| 1 | 1 | 4 | 6 | 77 |
| 1 | 2 | 3 | 6 | 3 |
| 2 | 1 | 3 | 6 | 3 |
| 1 | 2 | 4 | 6 | 15 |
| 2 | 2 | 4 | 5 | 2 |

The $2$-row, $4$-column result is $1+6+20+50=77$. The relation $\Delta_{12}\Delta_{34}-\Delta_{13}\Delta_{24}+\Delta_{14}\Delta_{23}=0$, where $\Delta_{ij}=\det Z_{\{i,j\}}$, removes one quadratic product. For three rows and four columns the total is $1+4+10=15$. The separate Euler and $D_C$ blocks of Section 3.2 have full column rank through degree eight for $m=n=2$, with 494 and 12,869 positive-degree columns at widths one and two.

There are 408 minor tests, each for both maps, and 24 checks of the displayed relation. Orthogonal rows with Pythagorean lengths give exact rational velocities. The residual is chosen first and determines $Y=AB-E$. These minor tests use 144 settings of $A$, $B$, $E$ and $\beta$, and the same settings test the remainder, variation and Gram formulas. A width-one grid gives 150 critical-point tests.

For 126 finite estimates take $A$ with rows $e_1^\top,e_2^\top$ in three coordinates, $B=e_1$, $Y=(0,k)^\top$ and dilate both factors by $t$. Each of $G,H^\top$ has only two nonzero entries $t^3,-kt$ in one column or row. Calling the matrix $X$ and $a=\|X\|^2+h^2$, the verifier checks

$$
\|X/\sqrt a-e_1e_1^\top\|^2\le(k^2+1)/t^4
$$

by clearing denominators and checking signs before squaring, for $k\in\{1,2,5\}$, $h\in\{0,1,12\}$ and $t=10^j$, $j\in\{1,2,4,8,16,32,64\}$, where $h=0$ stands for the polar map $T$. These include a rank-one gradient in a two-by-three space.

**Scope.** The theorems are proved by hand, with finite exact checks. No Lean formalization of these proofs is claimed. Global existence and uniqueness across rank changes for $T$, discrete Muon, momentum, weight decay and global-minimum probabilities under singular initialization laws remain outside the conclusions.

---

## References

[1] C. Kang, J. Yun, B. Shin, Y. Cho and C. Yun. Uniform Spectral Growth under Factor-wise Gradient Orthogonalization in Low-Rank Matrix Factorization. arXiv:2602.06385v2.

[2] B. Sturmfels. Algorithms in Invariant Theory. Second edition, Springer, 2008, Theorem 3.2.1, p. 85.

[3] C. Li and Y. Zeng. A Sharp Width Threshold for Polynomial First Integrals of Scalar-Input Spectral Gradient Flow. Zenodo, 10 December 2026. DOI 10.5281/zenodo.25036065. Accompanying Theory-Notes sources, studyhub-lab, revision 6018b062, specgf-scalar-input-width.

[4] M. Rhee, J. Simon and D. Karkada. Muon learns balanced solutions in matrix factorization without slow saddle-to-saddle dynamics. arXiv:2606.30509v2.

[5] S. Marcotte, R. Gribonval and G. Peyré. Abide by the Law and Follow the Flow: Conservation Laws for Gradient Flows. arXiv:2307.00144.

[6] S. Marcotte, R. Gribonval and G. Peyré. Keep the Momentum: Conservation Laws beyond Euclidean Gradient Flows. arXiv:2405.12888.

[7] P. Cheridito, A. Jentzen and F. Rossmannek. Gradient descent provably escapes saddle points in the training of shallow ReLU networks. Journal of Optimization Theory and Applications 203 (2024), 2617-2648.

[8] J. Liu, S. Chen, J. Liu and C. Xu. A Continuous-Time Analysis of Smoothed Matrix-Polar Spectral Gradient Flows for Muon-Type Optimization. arXiv:2608.01911.

[9] B. Bah, H. Rauhut, U. Terstiege and M. Westdickenberg. Learning deep linear neural networks: Riemannian gradient flows and convergence to global minimizers. Information and Inference: A Journal of the IMA 11(1) (2022), 307-353. DOI 10.1093/imaiai/iaaa039.

[10] J. Ma, Y. Huang, Y. Chi and Y. Chen. Preconditioning Benefits of Spectral Orthogonalization in Muon. arXiv:2601.13474 (2026).

Large language models (Claude Opus, Gemini, and GPT/Codex) were used in proof search, exact-integer verification, and drafting. I directed the research, set the verification standards, reviewed all results, and take full responsibility for the content.

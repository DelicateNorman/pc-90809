# A bound on the lowest eigenvalue sum at fixed Schmidt spectrum

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

## Result and scope

Use the notation of [PC-90809](https://github.com/OpenRSI-Foundation/physics-commons/issues/6353). Let $m\ge3$, $n\ge2$, and let $\Phi:M_m\to M_n$ be positive and trace preserving. For a pure unit input of ordered Schmidt coefficients $s_1\ge\cdots\ge s_m\ge0$, let $F_k$ be minus the sum of the $k$ smallest eigenvalues after applying $\mathrm{id}\otimes\Phi$. Write $R_k$ for the sum of the $k$ largest products $s_i s_j$, $i<j$. Set
$$
 K=\binom m2,\qquad N=\binom{m-1}2,\qquad k=K-1\le mn,\qquad L=k-N=m-2.
$$

**Theorem.** If $s_{m-1}>0$, put $b=s_m/s_{m-1}$. Then
$$
 F_k-R_k\le s_{m-1}^2 L\,\frac{b(1-b)}{3+b}
 \le (7-4\sqrt{3})\,L s_{m-1}^2. \tag{1}
$$
If $s_{m-1}=0$, the excess is nonpositive. In the first target of the question, for **every** $n\ge2$,
$$
 F_2\le s_1(s_2+s_3)+\frac{287}{5000}s_2^2
 \qquad (m=3). \tag{2}
$$

Section 5 also proves the conjectured inequality whenever the negative mass of the unweighted first $m-1$ input compression is at most $N-bL/3$. Whether the additive error can be dropped in general remains open. The argument also yields (1) with $L=k-N$ for any $N<k\le\min(K,mn)$ **on the restricted family** $s\propto(1,\ldots,1,b)$.

The prior general bound of [Abylkairov, #6426](https://github.com/sultan11th/physics-commons-research/blob/866c7b014bd0b919222010fd57482be4a1fe3eff/pc-90809/proof.md) has uniform coefficient $0.0934L$. The output phase estimate of [#6854](https://github.com/JD-AI-Research-Labs/physics-commons-pc90809/blob/b7698dd8163476acf7b1d18281e7d840f9972301/phase.md) gives $0.0804$ for $m=3$. We use those reductions and phase estimates. The new step is to order the squared last-row norms of a maximizing subspace and bound the sum of the smallest $N$ using the negative spectrum of the compression. This changes the multiplicity of a loss term from $k$ to $k-N$. We give all needed arguments below.

## 1. Pair bound and reduction

In Schmidt bases, let $C_{ij}=\Phi(|i\rangle\langle j|)$ and $C=(C_{ij})$. The output is $SCS$ with $S=\operatorname{diag}(s)\otimes I_n$. For a unit output vector $f$, the matrix $C(f)=(f^* C_{ij} f)_{ij}$ is positive semidefinite by positivity of $\Phi$ (apply the map to the rank-one projector with conjugated input coordinates). These matrices sum to $I_m$ over any orthonormal basis of outputs, since $\operatorname{Tr}C_{ij}=\delta_{ij}$. In particular $0\le C(f)\le I_m$.

The trace norm of each $C_{ij}$ is at most one. Indeed, write $C_{ij}=U|C_{ij}|$ with $U$ unitary. In an eigenbasis of $U$ the sum of absolute diagonal entries equals the trace norm. Each is bounded by $\sqrt{C(f)_{ii} C(f)_{jj}}$, so Cauchy–Schwarz gives the assertion. If $P$ is an orthogonal projector then $\|P_{ij}\|\le1/2$ for $i\ne j$ by unitarity of $2P-I$. Consequently each unordered pair contributes at most $s_i s_j$ to $-\operatorname{Tr}PSCS$, and diagonal contributions are nonpositive. In particular the excess is nonpositive if $s_m=0$ and $k=K-1$.

For $k=K-1$, the only omitted pair can be taken as $(m-1,m)$, also in ties. For fixed $P$, subtracting $R_k$ leaves nonpositive coefficients on every monomial involving any $s_i$ with $i\le m-2$. Lowering those entries to $s_{m-1}$ therefore only increases this difference. Maximizing over rank-$k$ projectors gives $F_k-R_k$ by the variational principle. Homogeneity now reduces the problem to $s=(1,\ldots,1,b)$, with a factor $s_{m-1}^2$ on the excess. On this family, before normalizing the vector, $R_k=N+Lb$ for all $k=N+L$ in the stated range, and we work in that range for the rest of the proof.

## 2. A bound from the compression

We use the phase estimate of #6854, which refines the lower bound of [vom Ende and Cichy, Corollary 1](https://arxiv.org/abs/2505.15615v2).
$$
 D=I+C\ \ge\ C(f)\otimes ff^* . \tag{3}
$$
Indeed, in a basis containing $f$ take $z$ with independent uniform unit phase coordinates. Expanding the mean of the positive operator $C(z)\otimes zz^*$ gives $I+C-\sum_g C(g)\otimes gg^*$, where $g$ ranges over the basis and $C(z)$ uses the same quadratic definition. The two phase pairings overlap in the all-equal indices, explaining the subtraction. Dropping positive terms proves (3).

Let $B$ be the compression of $C$ to the first $m-1$ inputs. Its negative eigenvalues have magnitude at most one by (3), and total magnitude at most $N$ by the pair bound applied to the negative spectral projector.

Take any rank-$k$ projector $P$. Choose an orthonormal basis $v_l=x_l+e_m\otimes y_l$ of its range which diagonalizes the compression of $e_me_m^*\otimes I_n$ there, with $x_l$ in the first $m-1$ inputs. Thus the $x_l$ are mutually orthogonal, as are the $y_l$. Order
$$
 r_1\ge\cdots\ge r_k,\qquad r_l=\|y_l\|^2,\qquad
 d_l=-x_l^* B x_l,\qquad \sigma=N-\sum_l d_l.
$$
Then
$$
 \sum_{l>L} r_l\le \sigma. \tag{4}
$$
To see this, for $x_l\ne0$ let $c_l=\max(0,d_l/(1-r_l))$, and otherwise put $c_l=0$. We have $0\le c_l\le1$ and $\sum c_l\le N$ by applying the pair bound to the projector onto the normalized $x_l$ with $d_l>0$. So
$$
 \sum d_l\le\sum(1-r_l)c_l\le\sum_{l>L}(1-r_l)
$$
by filling the $N$ largest weights first. This proves (4) and covers zero rows and ties.

## 3. Two estimates for a single vector

Suppress the index $l$. Write $y=\sqrt r f$ with $f$ unit (arbitrary if $r=0$), $e=e_m\otimes f$, $T=r e^*Ce$, $J=-2\sqrt r\,\mathrm{Re}(x^*Ce)$. The contribution to the objective is $d+bJ-b^2T$. By $D\ge0$ on $v$,
$$
 J-bT\le 1-d+(1-b)r, \tag{5}
$$
since $0\le T\le r$.

For a second estimate let $t\ge0$ and
$$
 M=1+\frac{t}{m-1},\qquad Z=1+t,\qquad Y=Z-1/M.
$$
We claim that
$$
 \sqrt{tY}+\sqrt{Z(b+Y)}\ge1
 \quad\Longrightarrow\quad J-bT\le1-d+t. \tag{6}
$$
This is the one-vector version of the estimate in #6854, with its $\kappa=1$ and $X=t$. Decompose $x=u\otimes f+v_\perp$ with all rows of $v_\perp$ orthogonal to $f$, and put
$$
 Q=\|u\|^2,\quad U=u^*C(f)u,\quad
 H=\sqrt r|u^*C(f)e_m|,\quad G=\sqrt r|v_\perp^*Ce|.
$$
Here $u_m=0$. Then $J\le2G+2H$ and
$$
 H^2\le TU,\qquad H^2\le(r-T)(Q-U)
$$
by Cauchy–Schwarz for $C(f)$ and $I-C(f)$. The positive residual in (3) on $x,e$ gives $G^2\le r(1-r-d-U)$ and the column bound $\sum_{i<m}\|C_{im}f\|^2\le m-1$ gives $G^2\le r(m-1)(1-r-Q)$. Hence
$$
 2G\le r/M+(1-r-d-U)+t(1-r-Q).
$$
For $r>0$ this follows from $2G\le r/M+MG^2/r$ and the two estimates. At $r=0$ both parenthesized quantities are nonnegative. The hypothesis in (6) and weighted AM–GM give
$$
 2H\le ZU+(b+Y)T+t(Q-U)+Y(r-T).
$$
Adding proves (6), because $Z=1+t$ and $Y=Z-1/M$.

Use (6) on the first $L$ vectors and (5) on the remaining $N$. By (4),
$$
 -\operatorname{Tr}PSCS\le (1-b)(N-\sigma)+bk+bLt+b(1-b)\sigma
 =R_k+bLt-(1-b)^2\sigma. \tag{7}
$$

## 4. Parameters

For all $m$ take $t=(1-b)/(3+b)$. Since $Y\ge t$ and $(1+t)(b+t)=(1-t)^2$, (6) holds. Maximizing $bt$ on $[0,1]$ gives $7-4\sqrt3$ at $b=2\sqrt3-3$. This proves (1).

For $m=3$, take $0\le t\le 3/11$. Here $Y=t(3+t)/(2+t)\ge36t/25$. Set
$$
 b(t)=\frac{(1-6t/5)^2}{1+t}-Y
 =\frac{11t^3-88t^2-170t+50}{25(t+1)(t+2)}.
$$
The continuous function runs from $1$ to $-13/350$, so every required $b$ occurs. For such $t$ the hypothesis of (6) holds. It remains to check $t b(t)\le287/5000$. Multiplying the difference by $5000(t+1)(t+2)$ gives
$$
 q(t)=-2200t^4+17600t^3+34287t^2-9139t+574.
$$
On the interval $q''\ge68574$. At $a=3/25$, direct substitution gives $q(a)>1$ and $|q'(a)|<166$. Thus
$$
 q(t)\ge 1-166|t-a|+34287(t-a)^2>0
$$
by the negative discriminant, proving (2).

## 5. A spectral refinement and an exact case

The same estimates yield a bound involving only the fixed compression $B$, independently of the maximizing projection. Put $\mu=b(1+t)\le1$ with $t=(1-b)/(3+b)$, and $D_B=\operatorname{Tr}(-B)_+$. Then on the reduced family, for **every** rank $1\le j\le mn$,
$$
 F_j\le j\mu+(1-\mu)D_B,
 \qquad\text{equivalently}\qquad
 \operatorname{Tr}(-SCS-\mu I)_+\le(1-\mu)D_B. \tag{8}
$$
Indeed choose the basis in Section 2 for a projector of rank $j$, requiring only orthogonality of the $x_l$, and retain the $c_l$ defined there. Then $\sum_l c_l\le D_B$ by the variational principle. Take (5) with weight $c_l$ and (6) with weight $1-c_l$ to obtain, using $d_l\le(1-r_l)c_l$,
$$
 d_l+bJ_l-b^2 T_l
 \le \mu+(1-\mu)c_l-(1-b)^2 r_l c_l.
$$
Summing proves (8), since the trace of a positive part is the maximum over all projection ranks including zero.

For $k=K-1$ and arbitrary Schmidt data with $s_{m-1}>0$, reducing only the coefficients as in Section 1 keeps $B$ fixed. Thus
$$
 F_k-R_k\le s_{m-1}^2\frac{1-b}{3+b}\left[b L-3(N-D_B)\right]. \tag{9}
$$
In particular the conjectured inequality holds whenever $N-D_B\ge b L/3$. For $m=3$, only the negative mass of the two-input compression is needed for this test, and the sufficient condition is $D_B\le1-b/3$. This condition is sufficient only. Transposition attains the sharp value with $D_B=N$.

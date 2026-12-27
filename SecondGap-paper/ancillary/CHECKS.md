# Companion verification notes

Equation numbers refer to the accompanying manuscript. Array indices start at zero. All checks use data in this directory and the Python standard library. The proof needs the first check only. The remaining six provide tests of the formulas, algorithm and data from different directions.

| Script | Additional input in this directory | Purpose |
|---|---|---|
| [verify.py](verify.py) | certificate.json | Full check of Lemma 5.1 and Proposition 5.2 |
| [integer_check.py](integer_check.py) | certificate.json | Second full check, with integer scaling, path diagrams and a different positivity test |
| [geometry_check.py](geometry_check.py) | integer_check.py | Compare ten tensor formulas with expansions of the commutator, keeping the free slots |
| [compare_expansions.py](compare_expansions.py) | both full checkers and certificate.json | Compare the expansions of every separate summand and the reduction of each diagram |
| [low_order.py](low_order.py) | verify.py | Check the hand calculations in Proposition 3.2 and Proposition B.1 |
| [audit.py](audit.py) | verify.py and certificate.json | Reverse Schur tests, endpoint models, two hand divergences and five rejection tests |
| [orbit_test.py](orbit_test.py) | certificate.json | Evaluate the full right hand side of (31) on a homogeneous example with nonzero cancellation |

[run_all.py](run_all.py) is a launcher, not an additional hypothesis or a source of intermediate data. The [recorded output](expected.txt) can be removed without affecting any calculation.

## 1. Four lower bounds, including the gradient of the cubic trace

Let \(N=10^{74}\). Use the table unchanged for the polynomial identity (31). For the inequality (21), also test four modifications of the controls, always starting from their original entries. Each line applies to all three Bernstein control matrices of that block.

| Block | Row | Tensor after the permutation sum | Subtract from the specified diagonal |
|---|---|---|---|
| 23 | 0 | \(2f-3u\) | \(N\) |
| 24 | 0 | \(g\) | \(N\) |
| 25 | 0 | \((a^2)\mathbin{\lrcorner}T=\nabla g/3\) | \(9N\) |
| 28 | 1 | \(2(2a^3-3ua)\) | \(N/4\) |

No off-diagonal term is discarded. For any tensor tuple \(F\), the inequality \(M-\gamma e_i e_i^{\mathsf T}>0\) implies
\[
 \sum_{j,k}M_{jk}\langle F_j,F_k\rangle\ge\gamma |F_i|^2.
\]
Indeed the same matrix inequality applies separately to each tuple of real frame components. The factor \(2t\) on side one and the normalization \(X=Z/(2N)\) now give exactly the four terms in (21). The scalar control values are all strictly greater than \(2N\).

The first checker matches the raw index lists and checks leading principal minors. The second one contracts the squared norm of the difference between the actual and expected tensors and verifies zero by the permutation and index rules alone. It also tests each shifted matrix by completing squares after multiplying by four. The weaker common lower bound in audit.py is a separate test on all 138 original matrices.

## 2. The residual calculation

Given the tensor rules in Section 2, the following is sufficient to implement the computation in a different language.

1. Form the scalar polynomial (26) and multiply by \(t(1-2t)\). Accumulate terms in a map keyed by a contraction and two exponents of \(t,u\). The empty contraction represents one.
2. Add each of the 46 block contributions (27)–(28), with its side multiplier, using the indicated row and column permutations. The same ordinal frame label can be used in two monomials only after their internal summation labels have been separated. Connect corresponding free slots.
3. Subtract the divergence of the 259 monomials (22) by the product rule. For each differentiation use the original free label as the new derivative slot. The coefficients are constant on the hypersurface.
4. Eliminate metrics and relabel symmetric contractions by exact multigraph equivalence. A closed metric loop contributes \(u^{-1}\). Retain the entire edge multiplicity record.
5. Remove loops and full contractions by (3), (7)–(9), (11), (13) and (14). Use fresh summation labels in every substitution. An irreducible diagram is retained with its full polynomial. Sum and compare every coefficient with zero.

In the primary calculation 526 diagrams have neither \(U\) nor \(W\), 353 have one \(U\), 65 have two \(U\)'s and 58 have one \(W\). There are 1,002 diagrams in the accumulated residual before the trace and contraction substitutions. The 1,151 diagrams reported by compare_expansions.py form the larger union before cancellation between different summands.

The second checker encodes \(B'=2U,\ C'=20W\). For the comparisons only, an alternative diagram with \(b\) copies of \(B'\) and \(c\) copies of \(C'\) is converted back by multiplying by \(2^b20^c\). The integer program computes twenty times the residual. Thus the first comparison multiplies the primary expansion by twenty. When comparing reductions of individual diagrams, the primary input is multiplied by the input diagram's own factor \(2^b20^c\).

## 3. What the open-index calculation assumes

The following are geometric inputs to geometry_check.py. Their proofs are in Section 2.

* \(a,T\) are symmetric and trace free, \(|a|^2=1\), \(a\mathbin{\lrcorner}T=0\). The alternating covariant Hessian is given by the Gauss commutator (2).
* The contracted commutator for \(\Delta a\) is \(\sum_k(\mathcal C_{jk}a)_{ik}\). The first check reduces it to \(-ta\). Differentiating the constant norms gives \(|T|^2=t\), \(\operatorname{tr}_{12}H=0\), \(a\mathbin{\lrcorner}H=-L\), \(T\mathbin{\lrcorner}H=0\), where these contractions use only the first three slots of \(H\).
* Equations (4), (5) and (12) follow from symmetrization and covariant differentiation. Use the product rule, \(\nabla a=T,\ \nabla T=H\), and the parallel metric. The orthogonal projection and the Laplacian of the constant \(|T|^2\) give \(|2U|^2=-4\langle\Delta T,T\rangle-|2D|^2\).

The ten comparisons concern \(\Delta a\), the formulas for \(2D,20E\), the trace of \(2U\), its contractions with \(a,T,2U\), the trace of \(20W\) and its contractions with \(a,T\). The script calculates the latter three by differentiating contractions of \(H\) before simplification. It compares them with the second checker's rules obtained by differentiating the simplified contractions of \(2U\). For instance, with \(Y=a,T\), a fixed derivative slot \(m\) and \(J'=2D,\ K'=20E\), the two expressions are
\[
\begin{split}
 20\nabla_m(Y\mathbin{\lrcorner} H)
 -20(\nabla_mY)\mathbin{\lrcorner} H
 -10Y\mathbin{\lrcorner}\nabla_mJ'-Y\mathbin{\lrcorner}K'_m,\\
 10\nabla_m(Y\mathbin{\lrcorner} B')
 -10(\nabla_mY)\mathbin{\lrcorner} B'-Y\mathbin{\lrcorner}K'_m .
\end{split}
\]
The derivative slot in the first line is the slot appended to \(H,J'\). Negative labels for uncontracted slots are kept distinct. This script does not specialize \(n\) or impose a constant cubic trace. It checks the algebraic implications of the stated geometric inputs.

## 4. Supplemental models and deliberate changes

The two endpoint models in audit.py use the three spaces ordered \(+,0,-\), each of dimension \(m=1\) or \(2\). Write \(D_0=\operatorname{diag}(I_m,0,-I_m)\), \(r^2=1/(2m)\), and \(\tau^2=1/(12m^2)\). Set
\[
 a=rD_0,\qquad U=3\operatorname{Sym}\big(a\otimes(a^2-r^2 I)\big).
\]
Use real or complex multiplication to set \(T(x,z,y)=\tau\langle xy,z\rangle\) for vectors from the three respective spaces. Extend symmetrically and set the components with two slots in the same space to zero. Every side-one tensor is evaluated by direct summation. At \(t=0\) the side-zero monomials vanish because they all contain \(T\) or \(U\).

The change tests work in memory, restoring each value afterwards. They set one scalar control and one diagonal entry negative, then change one scalar, one field coefficient and one off-diagonal matrix entry by one unit. The first two tests must fail an inequality. The last three must fail the formal residual test.

## 5. A nonzero cancellation with \(S=3n\)

In the real \(2\) by \(3\) matrix space with the Frobenius inner product let
\(x=\cos(\pi/8),\ y=\sin(\pi/8)\),
\(p=xE_{11}+yE_{22}\) and \(N_0=-yE_{11}+xE_{22}\).
Use the orbit of \(p\) under \(p\mapsto LpR^{\mathsf T}\) for \(L\in SO(2),R\in SO(3)\). Its stabilizer is discrete because the singular values are distinct and nonzero. The orbit is a closed hypersurface in the unit sphere. Take the unit normal \(N_0\) and the tangent frame
\[
 e_0=(E_{12}+E_{21})/\sqrt2,\quad
 e_1=(E_{21}-E_{12})/\sqrt2,\quad e_2=E_{13},\quad e_3=E_{23}.
\]
For \(J_{ij}=E_{ji}-E_{ij}\) in the appropriate square matrix space, generators satisfying \(L_k p-pR_k=e_k\) are as follows.

| \(k\) | \(L_k\) | \(R_k\) |
|---|---|---|
| 0 | \(J_{12}/(2y)\) | \(J_{12}/(2y)\) |
| 1 | \(J_{12}/(2x)\) | \(-J_{12}/(2x)\) |
| 2 | \(0\) | \(J_{13}/x\) |
| 3 | \(0\) | \(J_{23}/y\) |

The components of \(-(L_kN_0-N_0R_k)\) give
\(\lambda=(1+\sqrt2,1-\sqrt2,\sqrt2-1,-1-\sqrt2)\). Hence \(n=4,\ S=12\).
Write \(b=1/\sqrt{12}\) and \(X_0=1/x\), so \(X_0^2=4-2\sqrt2\).
In the rescaled frame the connection is
\[
 \Gamma_{kij}=b\langle L_ke_i-e_iR_k,e_j\rangle=bX_0 G_{kij}/2.
\]
Apart from skew symmetry in the last two slots, the nonzero entries are
\[
 G_{023}=1+\sqrt2,\quad G_{123}=1,\quad
 G_{203}=G_{213}=\sqrt2,\quad G_{302}=-G_{312}=2+\sqrt2 .
\]
The invariant tensors have constant components in the locally translated frame. Use
\[
 T_{ijk}=b(\lambda_i-\lambda_j)\Gamma_{kij},\qquad
 H_{ijkl}=-\sum_p\big(\Gamma_{lip}T_{pjk}+
           \Gamma_{ljp}T_{ipk}+\Gamma_{lkp}T_{ijp}\big).
\]
Then \(U=\operatorname{Sym}H\). After factoring out the common scalar factors, the direct calculation uses pairs of integers in \(\mathbb Z[\sqrt2]\) and rational coefficients. The orbit is homogeneous and closed, so the invariant divergence is constant and integrates to zero. At \(t=2/3,\ u=1/4\), equation (31) gives
\[
             -3\mathcal E_0+12\mathcal E_1-2P=0.
\]
All three terms are nonzero. This example tests the identity outside the interval used to prove positivity.

---
title: Relation bases and congruence bases
summary: Relation bases via Krylov matrices, and relations modulo polynomials: approximant bases at a generic order with completion, divide and conquer on the columns, divisibility chains.
order: 50
---

This page describes how the functions of [](nmod_poly_mat_relation_basis)
compute bases of modules of relations: by linear algebra on Krylov matrices in
general, and with polynomial matrix algorithms for the relations modulo
polynomials.

## Relation bases via Krylov matrices {#krylov}

Let $V$ be an $m \times D$ matrix and $M$ a $D \times D$ matrix, and let $s$ be
a shift. The basis in $s$-Popov form of the module of relations of $V$ with
respect to $M$ is given by the kernel of a Krylov matrix, computed as described
in [](algorithms/krylov/krylov-bases). In compact form, this kernel is given by
the minimal degrees $\delta_0, \ldots, \delta_{m-1}$, by the rows $(c_k, e_k)$
of the Krylov basis, for $0 \le k < r$, and by the $m \times r$ matrix $R$ of
the relations (see [](nmod_mat_extra#krylov)).

The basis $P$ is then the compression of $[-R \mid I]$ [@JNSV17, Lemma 7.22]:
the row $i$ of $P$ is

$$ x^{\delta_i} u_i - \sum_{0 \le k < r} R_{i,k} x^{e_k} u_{c_k}, $$

where $u_i$ is the $i$-th unit vector. The rows $(c, e)$ of the Krylov basis
are exactly those with $e < \delta_c$, so that the column $c$ of $P$ has degree
less than $\delta_c$ except for its diagonal entry, which is monic of degree
$\delta_c$.

### Approximants, M-Padé approximants and interpolants {#jordan}

The functions `nmod_poly_mat_approximant_basis_krylov`,
`nmod_poly_mat_interpolant_basis_krylov` and `nmod_poly_mat_mpade_basis_krylov`
form an $m \times D$ matrix $V$, $D$ being the sum of the orders, whose block
$b$ of columns holds the first $d_b$ coefficients of the column $b$ of the
input matrix $F$ (or of its expansion at the point $x_b$), where $d_b$ is the
order for this column. They compute the kernel of the Krylov matrix of $V$ with
respect to the Jordan matrix with blocks $(x_b, d_b)$ [@JNSV17, Section 1.2]:
for such a block, the product $p \cdot v$ of a polynomial $p$ by the
coefficient vector $v$ of a polynomial $f$ is the coefficient vector of
$p(x + x_b) f \bmod x^{d_b}$.

## Congruence bases {#congruence}

Congruence bases are relation bases modulo polynomials (systems of modular
equations).

**Notation.** $F$ is an $m \times n$ polynomial matrix, the moduli
$f_0, \ldots, f_{n-1}$ have degrees $d_j \ge 1$, $D = d_0 + \cdots + d_{n-1}$,
and $\deg(F_{*,j}) < d_j$; $s$ is the shift. The module is

$$ \{ p \in \K[x]^{1 \times m} \mid
      p F_{*,j} = 0 \bmod f_j \text{ for all } j \}; $$

its $s$-Popov basis $P^*$ has $s$-pivot degree
$\delta^* = (\delta^*_0, \ldots, \delta^*_{m-1})$, with
$|\delta^*| = \sum_i \delta^*_i \le D$.

`nmod_poly_mat_congruence_basis` first reduces the columns of $F$ modulo the
moduli, and ignores the columns with a constant modulus. Two cases are treated
apart:

- one row, $m = 1$: $p F_{0,j} = 0 \bmod f_j$ if and only if
  $f_j / \gcd(f_j, F_{0,j})$ divides $p$, so that the basis is the least common
  multiple of these polynomials;
- all moduli of the form $c x^d$: this is an approximant basis, computed by
  `nmod_poly_mat_approximant_basis` for the equivalent shift of [](#shift).

Otherwise, the algorithm is a divide and conquer on the columns ([](#dac))
whose leaves are solved by linear algebra ([](#krylov-leaves)) or by one
approximant basis ([](#approx)). The main reference is [@Nei2016, Section 2].

### Equivalent shifts {#shift}

The shift is first replaced by a shift with entries in $[0, (m-1)(D+1)]$ which
gives the same bases: the pivot degrees are at most $D$, so that gaps larger
than $D + 1$ between the sorted entries can be replaced by $D + 1$. The
computation then works with small integers whatever the input shift, and the
orders of the approximant bases do not grow with useless amplitude. In the same
way, for a leaf with one column, the pivot degrees are at most the degree of
its modulus, and the shift is normalized for this degree. Indeed, it may come
normalized for a much larger total degree, e.g. a Hermite-type shift; this
keeps the orders and degrees inside the leaf small.

### Congruence bases via approximant bases {#approx}

Consider the $(m+n) \times n$ matrix

$$ N = \begin{bmatrix} F \\ \diag(f_0, \ldots, f_{n-1}) \end{bmatrix} $$

and the shift $u = (s, \min(s), \ldots, \min(s))$. Let $A$ be a $u$-ordered
weak Popov approximant basis of $N$ at orders $\tau_0, \ldots, \tau_{n-1}$, and
let $[p \mid q]$ be the row $i$ of $A$ for some $i < m$, with $u$-row degree
$r_i = s_i + \delta_i$ (the pivot is on the diagonal).

(a) One has $\delta_i \le \delta^*_i$. By [@Nei2016, Lemma 2.1],
$[P^* \mid Q^*]$ with $Q^* = -P^* F \diag(f_0, \ldots, f_{n-1})^{-1}$ is in
$u$-Popov form with pivots in its first $m$ columns; its rows are approximants
of $N$ at any order, and a vector of the row space of a weak Popov matrix has
pivot degree at least that of the row with the same pivot index.

(b) One has $\deg(p_k) \le r_i - s_k$ and $\deg(q_j) < r_i - \min(s)$, hence
$\deg(p F_{*,j} + q_j f_j) < r_i - \min(s) + d_j$. So if $\tau_j \ge e + d_j$
for all $j$, with $e \ge \max_i(r_i) - \min(s)$, then $[p \mid q] N = 0$ and
$p$ is in the module with $s$-pivot index $i$ and degree
$\delta_i \ge \delta^*_i$.

From (a) and (b), the leading principal $m \times m$ submatrix of $A$ is an
$s$-ordered weak Popov basis of the module. Since
$\delta_i \le \delta^*_i \le D$, $e = \max(s) - \min(s) + D$ always works (for
$n = 1$ this is [@Nei2016, Lemma 2.5]).

**Generic order.** For generic $F$, the pivot degrees are those of the first
$D$ rows of the Krylov matrix, and $e$ is the smallest integer such that

$$ \sum_i \max(0, e - (s_i - \min(s))) \ge D. $$

For the uniform shift, this is $e = \lceil D / m \rceil$, so that the orders
are $d_j + \lceil D / m \rceil$ instead of $d_j + D$.

The algorithm starts from this generic value plus one, and tests (b) row by row
on the actual degrees of the entries of $A$, which proves that the rows which
pass are in the kernel of $N$.

**Completion.** The other rows are completed as in the kernel basis algorithm
of Zhou, Labahn and Storjohann ([@ZLS12, Theorem 3.9], see
[](algorithms/bases/kernel#zls)). Let $B$ be the submatrix of the rows of $A$
which do not pass, including its last $n$ rows (their pivots are in the last
$n$ columns: they are never in the kernel), let $t$ be their $u$-row degrees
and $K$ be a $t$-ordered weak Popov kernel basis of the residual, that is, of
$B N$ whose column $j$ is divided by $x^{\tau_j}$. Then the rows of $A$ which
pass and those of $K B$ form a $u$-weak Popov kernel basis of $N$, the pivot
index of a row of $K B$ being the index in $A$ of the row of $B$ at the pivot
index of the row of $K$ (the rows of $B$ are kept in the order of $A$, which
has its pivots on the diagonal). The number of rows of $K$ is the number of
rows among the first $m$ which do not pass.

**Zero rows.** A zero row $i$ of $F$ gives the relation $u_i$, the $i$-th unit
vector, and the other rows of the basis are relations between the nonzero rows
of $F$: these are computed in smaller dimension, without the zero rows. Zero
rows are frequent in the residuals of the divide and conquer, e.g. with equal
moduli and $n > m$.

### Divide and conquer on the columns {#dac}

This follows [@Nei2016, Algorithm 3], without the final recomputation from the
known degrees: the product of the two bases is returned. A node with several
columns which is not a Krylov leaf is split so that there is about half of the
conditions, that is, of the total degree of the moduli, on each side. A basis
$P_1$ is computed for the first columns, then the residual, which is formed by
the other columns of $P_1 F$ reduced modulo their moduli, then a basis $P_2$
for this residual and the shift $\rdeg_s(P_1)$, and the result is $P_2 P_1$.

**Products.** The operands $P_1$, $P_2$ and the residuals may have unbalanced
degrees, for inputs which are not generic; then one product at the largest
length would cost as if all entries had this length. To compute $A B$, the rows
of $A$ are grouped by the bit length of their degree; for each group $I$, the
inner indices $c$ are grouped by the bit length of
$\deg(A_{I,c}) + \deg(B_{c,*})$, and there is one product per group. With a
single group, this is `nmod_poly_mat_multiply`.

**Order of the columns.** Any order is valid. The columns are taken by
increasing degree of the modulus: the residual products are then computed for a
few large moduli instead of many small ones, whose reduction would discard most
of them (decreasing order: up to 1.4 times slower). There are two exceptions,
for moduli forming a divisibility chain (once sorted by decreasing degree, each
modulus is divisible by the next one):

- if $n > m$, the $m$ largest moduli come first, so that the other columns
  usually cost nothing ([](#chains));
- with a Hermite-type shift (amplitude at least the total degree of the moduli
  concerned), decreasing order: the increasing order makes the residuals
  non-generic, which costs completions (up to 5.5 times slower at $m = 16$,
  $n = 4$).

### Divisibility chains {#chains}

Suppose that the moduli form a divisibility chain and $n > m$. The divide and
conquer then starts with the $m$ columns of the $m$ largest moduli: if the
pivot degrees of their basis add up to the sum $d$ of their degrees, this basis
is the basis for all the columns. Indeed the quotient of $\K[x]^m$ by the
module is isomorphic to the submodule of
$\K[x]/(f_0) \times \cdots \times \K[x]/(f_{n-1})$ spanned by the $m$ rows of
$F$, whose dimension is at most $d$ since the $f_j$ form a chain; the module
for the first $m$ columns contains the module for all the columns and has the
same degree of determinant $d$, so that they are equal. This holds for generic
$F$: the other $n - m$ columns then cost nothing.

Similarly, inside [](#approx), if all the moduli divide the one of largest
degree $d_{\max}$, then the latter is a multiple of the minimal polynomial:
$\delta^*_i \le d_{\max}$, and generically $|\delta^*|$ is the sum of the
$\min(m, n)$ largest degrees when the moduli divide one another.

### Krylov leaves {#krylov-leaves}

`nmod_poly_mat_congruence_basis_krylov` computes the $s$-Popov basis by linear
algebra: it is given by the kernel of the Krylov matrix of the coefficient
vectors of $F$ with respect to the block diagonal matrix of the companion
matrices of the moduli ([](#krylov)).

Consider a node with $n < m$ columns, moduli of total degree $D$, and $m_z$
nonzero rows of $F$ (the approximant bases of [](#approx) set the zero rows
aside, the Krylov kernel does not), the shift having amplitude $a$ on these
rows. It is solved in this way if $D \le c \, m_z$, with, by default
([](guide/getting-started/tuning)),

- $c = 32$ if $a \ge D$ (Hermite type: the approximant leaves are slow);
- $c = 10$ if $2 D \le a m_z$ (spread pivot degrees, such as with the shift
  $(0, 1, \ldots, m-1)$ for $m \ge 32$) and the modulus has at most 52 bits
  with the AVX-512 IFMA kernel of FLINT's `nmod_mat_mul`, or at most 32 bits
  otherwise (the sizes where `nmod_mat_mul` has its fast kernel);
- $c = 6$ otherwise.

There is no factor in $n$: the alternative to Krylov at a node is to split it,
with Krylov at the smaller nodes.

Timings of December 2026 ($m = 16$ to $128$, $n = 1$ to $64$, $D = 4m$ to
$16m$, random and chain moduli; six machines with and without IFMA at 30 and 60
bits, two without IFMA at 40 and 50 bits, one with IFMA at 36 to 50 bits): at
most 1.04 times the best variant measured, in geometric mean for each machine,
modulus size and shift (uniform, $(0, 1, \ldots, m-1)$, random).

### Popov form {#popov}

The basis obtained by the divide and conquer is $s$-ordered weak Popov. When
the $s$-Popov form is requested, it is normalized as for approximant bases: see
[](algorithms/bases/general-orders#popov).

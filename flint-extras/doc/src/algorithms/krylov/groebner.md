---
title: Gröbner bases of modules of finite codimension
summary: Change of order, syzygy modules, interpolation at points and multivariate Hermite-Padé approximation, by the multivariate Krylov kernel with polynomials as input and output.
order: 80
---

The functions of [](nmod_mpoly_extra) use the multivariate Krylov kernel
([](algorithms/krylov/multivariate)) to compute reduced Gröbner bases of
submodules $N$ of $\K[X]^m$ of finite codimension, $X = (X_0, \ldots,
X_{r-1})$, for the module orders of [](module_ordering). In each case, $N$ is
described as the syzygy module of an $m \times D$ matrix $F$ and of commuting
$D \times D$ matrices $M_0, \ldots, M_{r-1}$: see
[](nmod_mat_extra#multi-krylov).

## From the kernel to polynomials {#polynomials}

The kernel gives the reduced Gröbner basis of the syzygy module in compact
form: the element $j$ is $\nu_j - \sum_t R_{j,t} b_t$, with leading monomial
$\nu_j$ and the $b_t$ in the monomial basis. The function
`nmod_mat_multi_krylov_get_mpoly` writes the terms by decreasing monomial for
the order of the computation (the leading one, then the basis monomials from
the last one, $R_{j,t}$ being zero for the $b_t$ larger than $\nu_j$), so that
each coordinate is sorted if the context has the base order of the computation,
for any module ordering and shift; the terms are sorted otherwise. No
combination is needed: the monomials of one coordinate are distinct.

## Multiplication matrices of a Gröbner basis {#from-groebner}

The function `nmod_mat_mulmat_set_mpoly_module_groebner` goes in the other
direction: from the reduced Gröbner basis of $N$, it computes the matrices
$M_k$ of the multiplication by the $X_k$ in $\K[X]^m / N$, and the coordinates
$F$ of $\varepsilon_0, \ldots, \varepsilon_{m-1}$, whose syzygy module is $N$.

The leading monomials give the standard monomials and the chains
([](algorithms/krylov/multiplication-matrices#staircase)): they are enumerated
in increasing order (a monomial whose divisors $X^e \varepsilon_i / X_k$ are
all standard is standard unless it is a leading monomial), with their chains
for each variable. The other terms give the normal forms of the leading
monomials: the element without its leading term, divided by its leading
coefficient, negated; each monomial must be standard, found in a table of the
basis.

Then the normal forms of the monomials of the border at the tops of the chains
are computed in increasing order by the border recurrence
([](algorithms/krylov/multiplication-matrices#border-recurrence)): a leading
monomial has the negated tail of its element, and another monomial $c$ of the
border is $X_l$ times a smaller monomial $c / X_l$ of the border, so that
$\operatorname{NF}(c) = \operatorname{NF}(c / X_l) M_l$, which only uses the
rows of $M_l$ already known.

## Change of order {#change-of-order}

The functions `nmod_mpoly_module_groebner_change_order` and
`nmod_mpoly_groebner_change_order` use the multivariate Krylov kernel with the
multiplication matrices as mosaic companion operators and $F$ the coordinates
of $\varepsilon_0, \ldots, \varepsilon_{m-1}$ (target order), whose syzygy
module is $N$, converted by `nmod_mat_multi_krylov_get_mpoly`: the result of
`nmod_mat_mulmat_set_mpoly_module_groebner` followed by
`nmod_mat_multi_krylov_kernel_mulmat`, except that the top rows of the matrices
are formed on demand ([](algorithms/krylov/multiplication-matrices#on-demand)).

The staircase, the chains and the normal forms of the leading monomials are
computed first, with the checks of `nmod_mat_mulmat_set_mpoly_module_groebner`;
then the products of the kernel form, by the border recurrence, only the top
rows that they use (the row of $M_k$ at the top of a chain is used only if a
row multiplied by $M_k$ is nonzero there), all those of $X_k$ at once when a
product uses half of them or more. For instance, from `ORD_DEGREVLEX` to
`ORD_LEX` for an ideal in shape position, often only the matrix of $X_{r-1}$ is
filled, and its top rows are all normal forms of leading monomials of the
input, read and not computed.

The products are those of the matrices formed beforehand, so the result is the
same (the value $-2$ for matrices which do not commute included), at a cost
which is at most about the same: $O(r D^3)$ operations, $D$ being the dimension
of $\K[X]^m / N$, and less memory when some top rows are not formed.

## Interpolation at points {#interpolation}

The function `nmod_mpoly_module_interpolant_basis` computes the module of the
$p = (p_0, \ldots, p_{m-1})$ such that $\sum_i F_{i,j} p_i(\alpha_j) = 0$ for
all the points $\alpha_j$, or its variant with multiplicities, and
`nmod_mpoly_groebner_vanishing_ideal` the vanishing ideal of the points. The
operators, and $F$ for the ideal, are those of
[](algorithms/krylov/structured#points) and
[](algorithms/krylov/structured#multiplicities).

## Multivariate Hermite-Padé approximation {#approximation}

Given $f = (f_0, \ldots, f_{m-1})$ in $\K[X]^m$ and a monomial ideal $J$ of
finite codimension, the approximants of $f$ modulo $J$ are the $p = (p_0,
\ldots, p_{m-1})$ such that $\sum_i p_i f_i = 0 \bmod J$. Their module contains
$J \varepsilon_i$ for all $i$.

The functions `nmod_mpoly_module_approximant_basis_box`,
`nmod_mpoly_module_approximant_basis_degree` and
`nmod_mpoly_module_approximant_basis_gens` use the kernel of
[](algorithms/krylov/structured#staircases) for the staircase of $J$ and the $m
\times D$ matrix of the coefficients of the $f_i$ on its monomials: the terms
of the $f_i$ are looked up in a table of the staircase, and those which are not
found are in $J$ and are not used.

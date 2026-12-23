---
title: Multiplication matrices
summary: The matrices of the multiplication by the variables in a monomial basis, computed from a reduced Gröbner basis by the border recurrence, with top rows formed on demand; commutation as a criterion for Gröbner bases.
order: 60
---

Let $N$ be a submodule of $\K[X]^m$, $X = (X_0, \ldots, X_{r-1})$, such that
$\K[X]^m / N$ has finite dimension $D$, and $<$ a module order. This page
describes how the matrices $M_k$ of the multiplication by the $X_k$ in the
basis $s_0 < \cdots < s_{D-1}$ of the standard monomials are computed from the
reduced Gröbner basis of $N$. The definitions are in [](nmod_mat_extra#mulmat),
and the form of these matrices is that of
[](algorithms/krylov/operators#mosaic-companion): the positions are split into
the *chains* $s, X_k s, \ldots, X_k^{d-1} s$, one for each standard monomial
$s$ not divisible by $X_k$, and only the rows of $M_k$ at the tops of the
chains are not unit vectors. The *top row* of the top $t$ is the normal form
$\operatorname{NF}(X_k t)$ of the monomial $X_k t$ of the border.

## The standard monomials {#staircase}

The standard monomials are enumerated in increasing order from the leading
monomials of the Gröbner basis, with their chains for each variable. A monomial
is taken once all its divisors $X^e \varepsilon_i / X_k$ are standard, as in
[](algorithms/krylov/multivariate#chunks): it is then standard unless it is one
of the leading monomials. The work is $O(r D)$ table operations.

This also checks the leading monomials: the quotient does not have finite
dimension if, for some position $i$ and variable $X_k$, there is no monomial
$X_k^a \varepsilon_i$, $a \ge 0$, among them; and they are not the minimal
generators of the module they generate if two are equal, or if one divides
another (one of them is then not reached by the enumeration).

## The border recurrence {#border-recurrence}

The top rows are computed by the recurrence of the first step of the FGLM
algorithm [@FGLM93]: the monomials $c$ of the border at the tops of the chains
are processed in increasing order;

- the normal form of a leading monomial is read in the Gröbner basis (it is the
  negated tail of its element, for a monic element),
- and any other $c$ is $X_l c'$ for a smaller monomial $c'$ of the border, so
  that

$$ \operatorname{NF}(c) = \operatorname{NF}(c') M_l, $$

a product which only uses rows of $M_l$ already known: those of monomials
smaller than $c$.

This costs $O(c_l D)$ operations for each of the at most $r D$ monomials of the
border, $c_l$ being the number of chains of the variable $X_l$ used, which is
chosen with the fewest chains (among those such that $c / X_l$ is in the
border).

The multivariate Krylov functions use this recurrence for their output
(`nmod_mat_multi_krylov_kernel_border`): the minimal monomials are the minimal
generators of a module of finite codimension, and the relations $R$ are their
normal forms on the basis. This cost is negligible compared with the kernel.

The matrix $F$ of the coordinate vectors of $\varepsilon_0, \ldots,
\varepsilon_{m-1}$ has for row $i$ the unit vector of $\varepsilon_i$ if it is
standard, and otherwise the normal form of the leading monomial
$\varepsilon_i$.

## Commutation and Gröbner bases {#commutation}

The recurrence can be run on any family $G$ of vectors with the shape of a
reduced Gröbner basis: leading monomials which are the minimal generators of a
monomial module of finite codimension, the other monomials standard. Its
matrices $M_k$ commute if and only if $G$ is a Gröbner basis (of the module it
generates), by the border basis criterion ([@Mou99]; [@KR05, Section 6.4]). The
argument for ideals applies to submodules with $F$ as above: if the $M_k$
commute,

$$ p \mapsto \sum_i F_i p_i(M) $$

is a morphism of $\K[X]$-modules, onto $\K^D$ by the chains, whose kernel
contains $G$ and has the standard monomials of $G$ as basis of the quotient.

This is not checked by the functions which take these matrices as input. See
[](algorithms/krylov/multivariate#non-commuting) for what happens when the
matrices do not commute, and `nmod_mat_mulmat_probably_commute` for a
randomized check.

## Top rows on demand {#on-demand}

A product $v M_k$ only needs the top rows of the chains at whose top the row
vector $v$ is nonzero ([](algorithms/krylov/operators#lazy)). The change of
order of [](nmod_mpoly_extra) runs the border recurrence only for the top rows
which the products of the kernel need. A product of rows by $M_k$ forms the top
rows of $M_k$ at the tops where some row is nonzero, recursively the normal
forms they depend on; when they are half of the tops of $X_k$ or more, all the
top rows of $X_k$ are formed.

**Order and termination.** The product $\operatorname{NF}(y) M_l$ reads the
rows of $M_l$ at the tops $s$ of its chains where $\operatorname{NF}(y)$ is
nonzero, that is $\operatorname{NF}(X_l s)$ if $X_l s$ is not standard. The
support of the normal form of a monomial $u$ of the border is made of standard
monomials smaller than $u$: for a leading monomial, those of the tail of its
element; for $u = X_l y$, the monomials $s$ of the support of
$\operatorname{NF}(y)$, smaller than $y$, give $X_l s < u$, which is standard
or (in the border) has its support below $X_l s$, by induction on the order. So
the dependencies of $\operatorname{NF}(c)$ ($\operatorname{NF}(c / X_l)$ and
the $\operatorname{NF}(X_l s)$) are monomials of the border smaller than $c$,
the recurrence only reads rows formed before, as when the monomials are taken
in increasing order, and it does not use the Gröbner property: the rows formed
are those of [](#border-recurrence), also for a family which is not a Gröbner
basis. The rows are formed by an explicit stack instead of recursion (the
chains of dependencies can be as long as the number of monomials of the
border).

**When a variable is filled.** All the top rows of $X_k$ are formed at once
when a product needs half of its top rows or more (the union of the tops where
the rows of a batch are nonzero, or the tops where $\operatorname{NF}(y)$ is
nonzero in the recurrence). The threshold one half is not critical: the
thresholds 1/4, 1/2, 3/4 and 1 form the same rows on 33 Gröbner bases of
polynomial systems (from `ORD_DEGREVLEX` to `ORD_LEX`, by simulation), except a
few percent of them on the cyclic and grid instances.

**Memory.** This stores the normal forms of the leading monomials, the matrices
of the variables filled, and the other rows formed ($D$ words each); all the
top rows would take $\sum_k c_k D$ words, for $c_k$ chains of $X_k$.

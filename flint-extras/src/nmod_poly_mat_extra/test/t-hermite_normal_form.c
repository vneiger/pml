/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod_poly_mat.h>
#include <flint/test_helpers.h>
#include <flint/profiler.h>

#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_utils.h"
#include "testing_collection.h"

#if __FLINT_VERSION < 3 || (__FLINT_VERSION == 3 && __FLINT_VERSION_MINOR < 3)
#  define MAT(i,j) (mat->rows[i] + j)
#else
#  define MAT(i,j) (nmod_poly_mat_entry(mat, i, j))
#endif

//#define NOTRANS

// verify Hermite form
int verify_hermite_form(const nmod_poly_mat_t hnf, const slong * pivind, const nmod_poly_mat_t tsf, slong rk, const nmod_poly_mat_t mat, flint_rand_t state)
{
    if (! tsf)
    {
        printf("~~~ upper, rowwise ~~~ transformation not provided, skipping verification\n");
        return 1;
    }

    // testing correctness
    // 0. dimensions
    if (mat->r != hnf->r || mat->c != hnf->c || mat->r != tsf->r || mat->r != tsf->c)
    {
            printf("~~~ upper, rowwise ~~~ INCORRECT: dimension mismatch\n");
            return 0;
    }

    // empty matrices are fine (checked by is_hermite, but done here otherwise
    // tsf does not pass test on tsf_deg >= 0)
    if (mat->r == 0 || mat->c == 0)
        return (rk == 0);

    // 1. unimodular transformation
    // upper bound on degree of determinant
    slong tsf_deg = nmod_poly_mat_degree(tsf);
    if (tsf_deg < 0)
    {
        printf("~~~ upper, rowwise ~~~ INCORRECT: transformation is zero\n");
        return 0;
    }
    ulong degdet = tsf->r * (ulong)tsf_deg;
    if (mat->modulus > 100*degdet)
    {
        if (!nmod_poly_mat_is_unimodular_randomized(tsf, state))
        {
            printf("~~~ upper, rowwise ~~~ INCORRECT: transformation is not unimodular (randomized test)\n");
            return 0;
        }
    }
    else
    {
        if (!nmod_poly_mat_is_unimodular(tsf))
        {
            printf("~~~ upper, rowwise ~~~ INCORRECT: transformation is not unimodular\n");
            return 0;
        }
    }

    // 2. tsf * mat == hnf
    nmod_poly_mat_t tmp;
    nmod_poly_mat_init(tmp, mat->r, mat->c, mat->modulus);
    nmod_poly_mat_mul(tmp, tsf, mat);
    if (! nmod_poly_mat_equal(tmp, hnf))
    {
        printf("~~~ upper, rowwise ~~~ INCORRECT: tsf * mat != hnf\n");
        nmod_poly_mat_clear(tmp);
        return 0;
    }

    // 3. hnf is in Hermite form
    // first prune zero rows since this is a requirement of is_hermite
    // (note that zero rows are necessarily the ones at rk ... rdim-1)
    for (slong i = rk; i < hnf->r; i++)
        for (slong j = 0; j < hnf->c; j++)
            if (! nmod_poly_is_zero(nmod_poly_mat_entry(hnf, i, j)))
            {
                printf("~~~ upper, rowwise ~~~ INCORRECT: nonzero row beyond the rank\n");
                nmod_poly_mat_clear(tmp);
                return 0;
            }
    // TODO later simplify, once pruning zero rows  in algorithms
    // + verify [bottom part of tsf] * mat == 0
    nmod_poly_mat_clear(tmp);
    nmod_poly_mat_init(tmp, rk, hnf->c, hnf->modulus);
    for (slong i = 0; i < rk; i++)
        for (slong j = 0; j < hnf->c; j++)
            nmod_poly_set(nmod_poly_mat_entry(tmp, i, j), nmod_poly_mat_entry(hnf, i, j));
    if (! nmod_poly_mat_is_hermite(tmp, ROW_UPPER))
    {
        printf("~~~ upper, rowwise ~~~ INCORRECT: hnf not in Hermite form\n");
        nmod_poly_mat_clear(tmp);
        return 0;
    }

    // 4. check pivind
    slong * check_pivind = flint_malloc(rk * sizeof(slong));
    nmod_poly_mat_echelon_pivot_index(check_pivind, tmp, ROW_UPPER);
    for (slong i = 0; i < rk; i++)
    {
        if (pivind[i] != check_pivind[i])
        {
            printf("~~~ verify_hermite_form ~~~ INCORRECT: pivot index is wrong\n");
            nmod_poly_mat_clear(tmp);
            return 0;
        }
    }

    flint_free(check_pivind);
    nmod_poly_mat_clear(tmp);
    return 1;
}

int verify_nongeneric_column_rank_profile(const nmod_poly_mat_t mat)
{
    // take copy of mat
    nmod_poly_mat_t copy;
    nmod_poly_mat_init_set(copy, mat);
    // retrieve the rank of mat
    slong * pivind = flint_malloc(mat->r * sizeof(slong));
    const long rk = nmod_poly_mat_weak_popov_iter(copy, NULL, NULL, pivind, NULL, ROW_LOWER);
    // reset copy
    nmod_poly_mat_set(copy, mat);

    // retrieve the rank of first rk columns of mat
    nmod_poly_mat_t view;
    nmod_poly_mat_window_init(view, copy, 0, 0, mat->r, rk);
    const long rk_sub = nmod_poly_mat_weak_popov_iter(view, NULL, NULL, pivind, NULL, ROW_LOWER);

    // clear
    nmod_poly_mat_window_clear(view);
    nmod_poly_mat_clear(copy);
    flint_free(pivind);

    if (rk == rk_sub)
    {
            printf("~~~ upper, rowwise ~~~ INCORRECT: CRP is actually generic\n");
            return 0;
    }
    return 1;
}

// verify matrix rank profile
// (warning, tests all leading submatrices, can be slow!)
int verify_matrix_rank_profile(const nmod_poly_mat_t mat, const slong * mrp)
{
    if (mat->r == 0 || mat->c == 0)
        for (slong i = 0; i < mat->r; i++)
            if (mrp[i] != -1)
            {
                printf("~~~ verify_matrix_rank_profile ~~~ INCORRECT for empty matrix\n");
                return 0;
            }
    slong * pivind = flint_malloc(mat->r * sizeof(slong));
    nmod_poly_mat_t sub;
    for (slong i = 0; i <= mat->r; i++)
    {
        for (slong j = 0; j <= mat->c; j++)
        {
            // create submatrix
            nmod_poly_mat_init(sub, i, j, mat->modulus);
            for (slong ii = 0; ii < i; ii++)
                for (slong jj = 0; jj < j; jj++)
                    nmod_poly_set(nmod_poly_mat_entry(sub,ii,jj), MAT(ii, jj));
            // compute rank of submatrix
            slong rk_sub = nmod_poly_mat_weak_popov_iter(sub, NULL, NULL, pivind, NULL, ROW_LOWER);
            // compute rank of matrix rank profile
            slong rk_mrp = 0;
            for (slong k = 0; k < i; k++)
                if (mrp[k] >= 0 && mrp[k] < j)
                    rk_mrp++;
            // compare
            if (rk_sub != rk_mrp)
            {
                printf("~~~ verify_matrix_rank_profile ~~~ INCORRECT submatrix [:%ld,:%ld]\n", i, j);
                return 0;
            }
            nmod_poly_mat_clear(sub);
        }
    }
    flint_free(pivind);
    return 1;
}

// verify row rank profile against the one computed by weak Popov form
int verify_rrp_against_weak_popov(const nmod_poly_mat_t mat, const slong * rrp, slong rk)
{
    nmod_poly_mat_t copy;
    nmod_poly_mat_init_set(copy, mat);
    slong * pivind = flint_malloc(FLINT_MAX(1, mat->r) * sizeof(slong));
    slong * rrp_wp = flint_malloc(FLINT_MAX(1, mat->r) * sizeof(slong));
    slong rk_wp = nmod_poly_mat_weak_popov_iter(copy, NULL, NULL, pivind, rrp_wp, ROW_UPPER);
    int res = (rk_wp == rk);
    for (slong i = 0; res && i < rk; i++)
        res = (rrp[i] == rrp_wp[i]);
    if (!res)
        printf("~~~ verify_rrp_against_weak_popov ~~~ INCORRECT\n");
    nmod_poly_mat_clear(copy);
    flint_free(pivind);
    flint_free(rrp_wp);
    return res;
}

// forget the values left by the previous algorithm
static void reset_profile(slong * vec, slong len)
{
    for (slong i = 0; i < len; i++)
        vec[i] = -2;
}

// test one given input for hermite form
int core_test_hermite_form(const nmod_poly_mat_t mat, int time, flint_rand_t state)
{
    // initialize pivind list and rank profiles
    slong max_rank = FLINT_MIN(mat->r, mat->c);
    slong * pivind = flint_malloc(max_rank * sizeof(slong));
    slong * mrp = flint_malloc(mat->r * sizeof(slong));
    slong * mrp2 = flint_malloc(mat->r * sizeof(slong));

    // init copy of mat
    nmod_poly_mat_t hnf;
    nmod_poly_mat_init(hnf, mat->r, mat->c, mat->modulus);

    // init unimodular transformation tsf such that hnf = tsf * mat
    nmod_poly_mat_t tsf;
    nmod_poly_mat_init(tsf, mat->r, mat->r, mat->modulus);

    int verif_hnf, verif_mrp;
    int res = 1; // conjunction of all verifications

    { // maxdeg, atomic
        nmod_poly_mat_set(hnf, mat);
        nmod_poly_mat_one(tsf);
        reset_profile(pivind, max_rank);
        timeit_t t0, t1;
        timeit_start(t0);
#ifdef NOTRANS
        slong rk = nmod_poly_mat_uref_maxdeg_atomic(hnf, NULL, pivind);
#else
        slong rk = nmod_poly_mat_uref_maxdeg_atomic(hnf, tsf, pivind);
#endif /* ifdef NOTRANS */
        timeit_stop(t0);
        timeit_start(t1);
#ifdef NOTRANS
        _normalize_uref(hnf, NULL, pivind, rk);
#else
        _normalize_uref(hnf, tsf, pivind, rk);
#endif /* ifdef NOTRANS */
        timeit_stop(t1);
        if (time)
            flint_printf("-- time (maxdeg - atomic - ur): %wd ms  (%wd + %wd)\n", t0->wall+t1->wall, t0->wall, t1->wall);
        timeit_start(t0);
#ifdef NOTRANS
        verif_hnf = verify_hermite_form(hnf, pivind, NULL, rk, mat, state);
#else
        verif_hnf = verify_hermite_form(hnf, pivind, tsf, rk, mat, state);
#endif /* ifdef NOTRANS */
        if (!verif_hnf)
            printf("HNF -- maxdeg-atomic -- failure.\n");
        res = res && verif_hnf;
        timeit_stop(t0);
        if (time)
            flint_printf("-- time (verif): %wd ms\n", t0->wall);
    }

    { // revlex, xgcd
        nmod_poly_mat_set(hnf, mat);
        nmod_poly_mat_one(tsf);
        reset_profile(pivind, max_rank);
        reset_profile(mrp, mat->r);
        timeit_t t0, t1;
        timeit_start(t0);
#ifdef NOTRANS
        slong rk = nmod_poly_mat_uref_revlex_xgcd(hnf, NULL, pivind, mrp);
#else
        slong rk = nmod_poly_mat_uref_revlex_xgcd(hnf, tsf, pivind, mrp);
#endif /* ifdef NOTRANS */
        timeit_stop(t0);
        timeit_start(t1);
#ifdef NOTRANS
        _normalize_uref(hnf, NULL, pivind, rk);
#else
        _normalize_uref(hnf, tsf, pivind, rk);
#endif /* ifdef NOTRANS */
        timeit_stop(t1);
        if (time)
            flint_printf("-- time (revlex - xgcd - ur): %wd ms  (%wd + %wd)\n", t0->wall+t1->wall, t0->wall, t1->wall);
        timeit_start(t0);
#ifdef NOTRANS
        verif_hnf = verify_hermite_form(hnf, pivind, NULL, rk, mat, state);
#else
        verif_hnf = verify_hermite_form(hnf, pivind, tsf, rk, mat, state);
#endif /* ifdef NOTRANS */
        if (!verif_hnf)
            printf("HNF -- revlex-xgcd -- HNF failure.\n");
        verif_mrp = verify_matrix_rank_profile(mat, mrp);
        if (!verif_mrp)
            printf("HNF -- revlex-xgcd -- matrix rank profile failure.\n");
        res = res && verif_hnf && verif_mrp;
        timeit_stop(t0);
        if (time)
            flint_printf("-- time (verif): %wd ms\n", t0->wall);
    }

    { // lex, xgcd
      // Warning! the mrp here is compared against the former
      // -- expect errors if former not computed
        nmod_poly_mat_set(hnf, mat);
        nmod_poly_mat_one(tsf);
        reset_profile(pivind, max_rank);
        reset_profile(mrp2, mat->r);
        timeit_t t0, t1;
        timeit_start(t0);
#ifdef NOTRANS
        slong rk = nmod_poly_mat_uref_lex_xgcd(hnf, NULL, pivind, mrp2);
#else
        slong rk = nmod_poly_mat_uref_lex_xgcd(hnf, tsf, pivind, mrp2);
#endif /* ifdef NOTRANS */
        timeit_stop(t0);
        timeit_start(t1);
#ifdef NOTRANS
        _normalize_uref(hnf, NULL, pivind, rk);
#else
        _normalize_uref(hnf, tsf, pivind, rk);
#endif /* ifdef NOTRANS */
        timeit_stop(t1);
        if (time)
            flint_printf("-- time (lex - xgcd - ur): %wd ms  (%wd + %wd)\n", t0->wall+t1->wall, t0->wall, t1->wall);
        timeit_start(t0);
#ifdef NOTRANS
        verif_hnf = verify_hermite_form(hnf, pivind, NULL, rk, mat, state);
#else
        verif_hnf = verify_hermite_form(hnf, pivind, tsf, rk, mat, state);
#endif /* ifdef NOTRANS */
        if (!verif_hnf)
            printf("HNF -- lex-xgcd -- HNF failure.\n");
        verif_mrp = 1;
        for (slong i = 0; i < mat->r; i++)
            if (mrp[i] != mrp2[i])
                verif_mrp = 0;
        if (!verif_mrp)
            printf("HNF -- lex-xgcd -- matrix rank profile failure.\n");
        res = res && verif_hnf && verif_mrp;
        timeit_stop(t0);
        if (time)
            flint_printf("-- time (verif): %wd ms\n", t0->wall);
    }

    { // Kannan-Bachem's algorithm
        nmod_poly_mat_set(hnf, mat);
        nmod_poly_mat_one(tsf);
        reset_profile(pivind, max_rank);
        reset_profile(mrp2, mat->r);
        timeit_t timer;
        timeit_start(timer);
#ifdef NOTRANS
        slong rk = nmod_poly_mat_hnf_ur_revlex_xgcd_delayed_zero(hnf, NULL, pivind, mrp2);
#else
        slong rk = nmod_poly_mat_hnf_ur_revlex_xgcd_delayed_zero(hnf, tsf, pivind, mrp2);
#endif /* ifdef NOTRANS */
        timeit_stop(timer);
        if (time)
            flint_printf("-- time (revlex - xgcd - delayedzero - ur): %wd ms\n", timer->wall);
        timeit_start(timer);
#ifdef NOTRANS
        verif_hnf = verify_hermite_form(hnf, pivind, NULL, rk, mat, state);
#else
        verif_hnf = verify_hermite_form(hnf, pivind, tsf, rk, mat, state);
#endif /* ifdef NOTRANS */
        if (!verif_hnf)
            printf("Hermite form -- revlex - xgcd - delayedzero - ur -- failure.\n");
        verif_mrp = 1;
        for (slong i = 0; i < mat->r; i++)
            if (mrp[i] != mrp2[i])
                verif_mrp = 0;
        if (!verif_mrp)
            printf("HNF -- revlex-xgcd-delayedzero-ur -- matrix rank profile failure.\n");
        res = res && verif_hnf && verif_mrp;
        timeit_stop(timer);
        if (time)
            flint_printf("-- time (verif): %wd ms\n", timer->wall);
    }

    { // Mulder-Storjohann's algorithm
        slong * rrp = flint_malloc(FLINT_MAX(1, max_rank) * sizeof(slong));
        nmod_poly_mat_set(hnf, mat);
        nmod_poly_mat_one(tsf);
        reset_profile(pivind, max_rank);
        reset_profile(rrp, max_rank);
        timeit_t t0, t1;
        timeit_start(t0);
#ifdef NOTRANS
        slong rk = nmod_poly_mat_uref_matrixgcd_iter(hnf, NULL, pivind, rrp, NULL);
#else
        slong udet = 1;
        slong rk = nmod_poly_mat_uref_matrixgcd_iter(hnf, tsf, pivind, rrp, &udet);
        // udet must be the determinant of the transformation
        nmod_poly_t det;
        nmod_poly_init(det, mat->modulus);
        nmod_poly_mat_det(det, tsf);
        if ((udet != 1 && udet != -1) || det->length != 1
            || det->coeffs[0] != ((udet == 1) ? 1 : mat->modulus - 1))
        {
            printf("HNF -- matrix-gcd -- udet failure.\n");
            res = 0;
        }
        nmod_poly_clear(det);
#endif /* ifdef NOTRANS */
        timeit_stop(t0);
        if (rk <= 0 && !nmod_poly_mat_is_zero(mat))
        {
            verif_hnf = verify_nongeneric_column_rank_profile(mat);
            if (time)
                flint_printf("-- time (matrixgcd - ur): %wd ms  (!early exit!)\n", t0->wall);
        }
        else
        {
            timeit_start(t1);
#ifdef NOTRANS
            _normalize_uref(hnf, NULL, pivind, rk);
#else
            _normalize_uref(hnf, tsf, pivind, rk);
#endif /* ifdef NOTRANS */
            timeit_stop(t1);
            if (time)
                flint_printf("-- time (matrixgcd - ur): %wd ms  (%wd + %wd)\n", t0->wall+t1->wall, t0->wall, t1->wall);
            timeit_start(t0);
#ifdef NOTRANS
            verif_hnf = verify_hermite_form(hnf, pivind, NULL, rk, mat, state);
#else
            verif_hnf = verify_hermite_form(hnf, pivind, tsf, rk, mat, state);
#endif /* ifdef NOTRANS */
        }
        if (verif_hnf && rk >= 0)
            verif_hnf = verify_rrp_against_weak_popov(mat, rrp, rk);
        if (!verif_hnf)
            printf("HNF -- matrix-gcd -- failure.\n");
        res = res && verif_hnf;
        timeit_stop(t0);
        if (time)
            flint_printf("-- time (verif): %wd ms\n", t0->wall);
        flint_free(rrp);
    }

    // the functions which directly give the Hermite form, without
    // transformation nor rank profiles: they must agree, since the Hermite
    // form is unique (hnf is that of nmod_poly_mat_hnf_ur_maxdeg_atomic)
    {
        nmod_poly_mat_t hnf2;
        nmod_poly_mat_init(hnf2, mat->r, mat->c, mat->modulus);
        nmod_poly_mat_set(hnf, mat);
        slong rk = nmod_poly_mat_hnf_ur_maxdeg_atomic(hnf, NULL, pivind);
        for (int algo = 0; algo < 4; algo++)
        {
            slong rk2;
            nmod_poly_mat_set(hnf2, mat);
            if (algo == 0)
                rk2 = nmod_poly_mat_hnf_ur_revlex_xgcd(hnf2, NULL, pivind, NULL);
            else if (algo == 1)
                rk2 = nmod_poly_mat_hnf_ur_lex_xgcd(hnf2, NULL, pivind, NULL);
            else if (algo == 2)
                rk2 = nmod_poly_mat_hnf_ur_revlex_xgcd_delayed_zero(hnf2, NULL, pivind, NULL);
            else
                rk2 = nmod_poly_mat_hnf_ur_matrixgcd_iter(hnf2, NULL, pivind, NULL, NULL);
            // negative rank: no generic column rank profile, checked above
            if (!(algo == 3 && rk2 < 0) && (rk2 != rk || !nmod_poly_mat_equal(hnf2, hnf)))
            {
                printf("HNF -- without transformation, algorithm %d -- failure.\n", algo);
                res = 0;
            }
        }
        nmod_poly_mat_clear(hnf2);
    }

    nmod_poly_mat_clear(hnf);
    nmod_poly_mat_clear(tsf);
    flint_free(pivind);
    flint_free(mrp);
    flint_free(mrp2);

    return res;
}

//** Test against the whole testing collection */
int collection_test_hermite_form(slong iter, flint_rand_t state)
{
    // input matrix
    nmod_poly_mat_t mat;

    long total_nb_tests =
            iter // number of iterations
            * 5 // number of mats (currently 5)
            * _test_collection_nb_primes
            * _test_collection_nb_minidims
            * _test_collection_nb_minidims
            * _test_collection_nb_minidegs;

    printf("Launching testing collection (%ld cases)\n", total_nb_tests);

    for (slong i_primes = 0; i_primes < _test_collection_nb_primes; i_primes++)
        for (slong i_rdims = 0; i_rdims < _test_collection_nb_minidims; i_rdims++)
            for (slong i_cdims = 0; i_cdims < _test_collection_nb_minidims; i_cdims++)
                for (slong i_degs = 0; i_degs < _test_collection_nb_minidegs; i_degs++)
                    for (slong it = 0; it < iter; it++)
                    {
                        const long prime = _test_collection_primes[i_primes];
                        const long rdim = _test_collection_minirdims[i_rdims];
                        const long cdim = _test_collection_minicdims[i_cdims];
                        const long len = _test_collection_minidegs[i_degs];
                        printf("prime %ld, rdim %ld, cdim %ld, length %ld.\n", prime, rdim, cdim, len);

                        nmod_poly_mat_init(mat, rdim, cdim, prime);

                        _test_collection_mat_zero(mat);
                        if (! core_test_hermite_form(mat, 0, state))
                        { printf("failed %s -- %s,\n...exiting\n", "uniform", "zero"); return 0; }

                        _test_collection_mat_uniform(mat, len, state);
                        if (! core_test_hermite_form(mat, 0, state))
                        { printf("failed %s -- %s,\n...exiting\n", "uniform", "uniform"); return 0; }

                        _test_collection_mat_test(mat, len, state);
                        if (! core_test_hermite_form(mat, 0, state))
                        { printf("failed %s -- %s,\n...exiting\n", "uniform", "test"); return 0; }

                        _test_collection_mat_sparse(mat, len, state);
                        if (! core_test_hermite_form(mat, 0, state))
                        { printf("failed %s -- %s,\n...exiting\n", "uniform", "sparse"); return 0; }

                        _test_collection_mat_rkdef(mat, len, state);
                        if (! core_test_hermite_form(mat, 0, state))
                        { printf("failed %s -- %s,\n...exiting\n", "uniform", "rkdef"); return 0; }

                        nmod_poly_mat_clear(mat);
                    }
    return 1;
}

TEST_FUNCTION_START(nmod_poly_mat_hnf, state)
{
    int i, result;

    /* TODO activate this for long test */
    if (0)
    {
        for (i = 0; i < 2 * flint_test_multiplier(); i++)
        {
            {
                result = collection_test_hermite_form(2, state);

                if (!result)
                    TEST_FUNCTION_FAIL("Failed Hermite form on testing collection\n");
            }
        }
    }
    else
    {
        for (i = 0; i < 100 * flint_test_multiplier(); i++)
        {
            ulong nbits = 2 + n_randint(state, 63);
            ulong rdim = n_randint(state, 11);
            ulong cdim = n_randint(state, 11);
            ulong deg = n_randint(state, 40);

            slong prime = n_randprime(state, nbits, 1);

            nmod_poly_mat_t mat;
            nmod_poly_mat_init(mat, rdim, cdim, prime);

            {
                nmod_poly_mat_randtest(mat, state, deg);
                result = core_test_hermite_form(mat, 0, state);
                if (!result)
                    TEST_FUNCTION_FAIL("prime = %wu, rdim = %wu, cdim = %wu, deg = %wu\n",
                                       prime, rdim, cdim, deg);
            }

            {
                nmod_poly_mat_randtest_sparse(mat, state, deg, 0.2);
                result = core_test_hermite_form(mat, 0, state);
                if (!result)
                    TEST_FUNCTION_FAIL("prime = %wu, rdim = %wu, cdim = %wu, deg = %wu\n",
                                       prime, rdim, cdim, deg);
            }

            nmod_poly_mat_clear(mat);
        }
    }

    TEST_FUNCTION_END(state);
}

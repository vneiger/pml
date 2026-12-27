/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Tuning framework: the knob variables and their table, for the tuning
 * build (see pml_tune.h). Compiled without the -DNAME=_pml_tune_NAME flags,
 * so that NAME gives the value of the build: params.h if any, else the
 * default of the module's private header. */

/* lstat with -std=c11; not needed on macOS, where this would hide
   sysctlbyname */
#if !defined(__APPLE__) && !defined(_POSIX_C_SOURCE)
# define _POSIX_C_SOURCE 200809L
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <sys/stat.h>
#if defined(__APPLE__)
# include <sys/types.h>
# include <sys/sysctl.h>
#endif

#include <flint/flint.h>

#include "tune/pml_tune.h"

/* where the defaults are, one private header per registry */
#include "nmod_poly_mat_extra/impl.h"

/* commit and compiler flags, written by the Makefile in build/tunelib */
#include "pml_tune_build_info.h"
#ifndef PML_TUNE_COMMIT
# define PML_TUNE_COMMIT "unknown"
#endif
#ifndef PML_TUNE_CFLAGS
# define PML_TUNE_CFLAGS "unknown"
#endif

/* the variables, at the value of the build */
#define PML_KNOB(name, type, lo, hi, flags, doc) type _pml_tune_##name = name;
#include "tune/registries.def"
#undef PML_KNOB

const pml_knob_struct pml_knobs[] =
{
#define PML_KNOB(name, type, lo, hi, flags, doc)                     \
    { #name, PML_TUNE_MODULE, PML_KNOB_TYPE_##type, &_pml_tune_##name, \
      (double) (name), (double) (lo), (double) (hi), (flags), (doc) },
#include "tune/registries.def"
#undef PML_KNOB
};

const slong pml_knobs_num = sizeof(pml_knobs) / sizeof(pml_knobs[0]);

/* the family of the build (PML_FAMILY in the private headers; the defaults
   of each family are read in pml_tune_family.c) */
const char * const pml_family_names[PML_NUM_FAMILIES] = { "IFMA", "aarch64", "other" };
#ifdef PML_FAMILY
const int pml_build_family = PML_FAMILY;
#else
const int pml_build_family = -1;
#endif

/* 1: set by a tuner of this run; 2: read from the previous params.h, kept */
static unsigned char _pml_knob_tuned[sizeof(pml_knobs) / sizeof(pml_knobs[0])];

/* the largest load of other programs over the tuners of the run, in CPUs
   (-1: unknown or no tuner run) */
static double _pml_tune_others_max = -1.0;

pml_knob_srcptr pml_knob_find(const char * name)
{
    slong i;
    for (i = 0; i < pml_knobs_num; i++)
        if (strcmp(pml_knobs[i].name, name) == 0)
            return pml_knobs + i;
    return NULL;
}

double pml_knob_get(pml_knob_srcptr knob)
{
    if (knob->type == PML_KNOB_TYPE_slong)
        return (double) *(const slong *) knob->var;
    return *(const double *) knob->var;
}

static void _pml_knob_store(pml_knob_srcptr knob, double value)
{
    if (value < knob->min)
        value = knob->min;
    if (value > knob->max)
        value = knob->max;
    /* (double) WORD_MAX is 2^63, which does not convert back to slong */
    if (knob->type == PML_KNOB_TYPE_slong)
        *(slong *) knob->var = (value >= 9223372036854775807.0) ? WORD_MAX
                               : (slong) floor(value + 0.5);
    else
        *(double *) knob->var = value;
}

void pml_knob_set(pml_knob_srcptr knob, double value)
{
    _pml_knob_store(knob, value);
    _pml_knob_tuned[knob - pml_knobs] = 1;
}

void pml_knob_try(pml_knob_srcptr knob, double value)
{
    _pml_knob_store(knob, value);
}

void pml_knob_reset(pml_knob_srcptr knob)
{
    _pml_knob_store(knob, knob->build_value);
    _pml_knob_tuned[knob - pml_knobs] = 0;
}

void pml_knobs_reset_all(void)
{
    slong i;
    for (i = 0; i < pml_knobs_num; i++)
        pml_knob_reset(pml_knobs + i);
}

int pml_knob_is_tuned(pml_knob_srcptr knob)
{
    return _pml_knob_tuned[knob - pml_knobs];
}

/*------------------------------------------------------------*/
/* random values for check-tune                               */
/*------------------------------------------------------------*/

/* splitmix64: no dependency on FLINT's state, usable before main */
static ulong _pml_tune_rand_next(ulong * s)
{
    ulong z = (*s += UWORD(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UWORD(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UWORD(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

static double _pml_tune_rand_unit(ulong * s)
{
    return (double) (_pml_tune_rand_next(s) >> 11) * (1.0 / 9007199254740992.0);
}

static void _pml_tune_print_value(FILE * out, pml_knob_srcptr knob, double v)
{
    /* WORD_MAX ("never" in a table of thresholds) is 2^63 as a double */
    if (knob->type == PML_KNOB_TYPE_slong && v >= 9223372036854775807.0)
        fprintf(out, "WORD_MAX");
    else if (knob->type == PML_KNOB_TYPE_slong)
        fprintf(out, "%lld", (long long) v);
    else
    {
        /* a double constant: keep a decimal point (6.0, not 6) */
        char buf[64];
        snprintf(buf, sizeof(buf), "%.17g", v);
        fprintf(out, "%s%s", buf, (strpbrk(buf, ".eE") == NULL) ? ".0" : "");
    }
}

void pml_tune_randomize_knobs(ulong seed, int verbose)
{
    ulong s = seed;
    slong i;

    for (i = 0; i < pml_knobs_num; i++)
    {
        pml_knob_srcptr knob = pml_knobs + i;
        double v;

        if (seed == 1)
            v = knob->min;
        else if (seed == 2)
            v = knob->max;
        else
        {
            const ulong c = _pml_tune_rand_next(&s) % 4;
            const double u = _pml_tune_rand_unit(&s);
            if (c == 0)
                v = knob->min;
            else if (c == 1)
                v = knob->max;
            else if (knob->min > 0 && knob->max > 64 * knob->min)
                v = knob->min * exp(u * log(knob->max / knob->min));
            else if (knob->min == 0 && knob->max > 64)
                v = (u < 0.125) ? 0.0 : exp(u * log(knob->max + 1.0)) - 1.0;
            else
                v = knob->min + u * (knob->max - knob->min);
        }
        _pml_knob_store(knob, v);
    }

    if (verbose)
    {
        fprintf(stderr, "pml tune: knobs randomized with seed %llu\n",
                (unsigned long long) seed);
        for (i = 0; i < pml_knobs_num; i++)
        {
            fprintf(stderr, "  %s = ", pml_knobs[i].name);
            _pml_tune_print_value(stderr, pml_knobs + i, pml_knob_get(pml_knobs + i));
            fprintf(stderr, "\n");
        }
    }
}

#if defined(__GNUC__)
__attribute__((constructor))
static void _pml_tune_init_from_env(void)
{
    const char * seed = getenv("PML_TUNE_SEED");
    if (seed != NULL && seed[0] != '\0')
    {
        const char * verbose = getenv("PML_TUNE_VERBOSE");
        const ulong s = strtoull(seed, NULL, 10);
        pml_tune_randomize_knobs(s, verbose != NULL && verbose[0] != '\0'
                                    && verbose[0] != '0');
        fprintf(stderr, "pml tune: PML_TUNE_SEED=%llu\n", (unsigned long long) s);
    }
}
#endif

/*------------------------------------------------------------*/
/* params.h                                                   */
/*------------------------------------------------------------*/

void pml_tune_cpu_model(char * buf, size_t len)
{
    snprintf(buf, len, "unknown");
#if defined(__linux__)
    {
        FILE * f = fopen("/proc/cpuinfo", "r");
        char line[512];
        if (f == NULL)
            return;
        while (fgets(line, sizeof(line), f) != NULL)
        {
            /* x86: "model name"; aarch64 often has none */
            if (strncmp(line, "model name", 10) == 0)
            {
                char * p = strchr(line, ':');
                if (p != NULL)
                {
                    p++;
                    while (*p == ' ' || *p == '\t')
                        p++;
                    p[strcspn(p, "\n")] = '\0';
                    snprintf(buf, len, "%s", p);
                }
                break;
            }
        }
        fclose(f);
    }
#elif defined(__APPLE__)
    {
        size_t n = len;
        if (sysctlbyname("machdep.cpu.brand_string", buf, &n, NULL, 0) != 0)
            snprintf(buf, len, "unknown");
    }
#endif
}

static void _pml_tune_upper(char * dst, const char * src, size_t len)
{
    size_t i;
    for (i = 0; i + 1 < len && src[i] != '\0'; i++)
        dst[i] = (src[i] >= 'a' && src[i] <= 'z') ? (char) (src[i] - 'a' + 'A') : src[i];
    dst[i] = '\0';
}

/* PATH.tmp, to be freed with flint_free: the values are written there, then
   the file is renamed, so that an error leaves the former one as it was */
static char * _pml_tune_tmp_path(const char * path)
{
    const size_t len = strlen(path) + 5;
    char * tmp = flint_malloc(len);
    snprintf(tmp, len, "%s.tmp", path);
    return tmp;
}

/* whether pml_tune_write_params can write to `path`, which is left as it is;
   not if this is a link or a special file (such as /dev/stdout), which the
   renaming would replace */
static int _pml_tune_can_write(const char * path)
{
    char * tmp;
    struct stat st;
    FILE * f;
    int ok;

    if (lstat(path, &st) == 0 && !S_ISREG(st.st_mode))
    {
        fprintf(stderr, "pml tune: cannot write %s, not a regular file\n", path);
        return 0;
    }

    tmp = _pml_tune_tmp_path(path);
    f = fopen(tmp, "w");
    ok = (f != NULL);
    if (ok)
    {
        fclose(f);
        remove(tmp);
    }
    else
        fprintf(stderr, "pml tune: cannot write %s\n", tmp);
    flint_free(tmp);
    return ok;
}

int pml_tune_write_params(const char * module, const char * path,
                          const char * tune_time, int dump_all)
{
    FILE * out;
    char cpu[256], guard[256], date[64];
    char * tmp = _pml_tune_tmp_path(path);
    time_t now = time(NULL);
    slong i, count = 0;
    int err;

    out = fopen(tmp, "w");
    if (out == NULL)
    {
        fprintf(stderr, "pml tune: cannot write %s\n", tmp);
        flint_free(tmp);
        return 1;
    }

    pml_tune_cpu_model(cpu, sizeof(cpu));
    _pml_tune_upper(guard, module, sizeof(guard));
    strftime(date, sizeof(date), "%Y-%m-%d %H:%M", localtime(&now));

    fprintf(out, "/* Generated by make tune for %s; do not edit.\n", module);
    fprintf(out, " * make tune-reset MOD=%s goes back to the defaults.\n", module);
    fprintf(out, " *\n");
    fprintf(out, " * date:       %s\n", date);
    fprintf(out, " * CPU:        %s\n", cpu);
    if (pml_build_family >= 0)
        fprintf(out, " * family:     %s (PML_FAMILY %d)\n",
                pml_family_names[pml_build_family], pml_build_family);
    fprintf(out, " * tuner CPU:  %s%s\n", pml_tune_cpu_choice(),
            (strncmp(pml_tune_cpu_choice(), "not chosen", 10) == 0
             && pml_tune_cpu_is_hybrid()) ? "; several core types" : "");
    fprintf(out, " * FLINT:      %s\n", FLINT_VERSION);
    fprintf(out, " * PML commit: %s\n", PML_TUNE_COMMIT);
    fprintf(out, " * CFLAGS:     %s\n", PML_TUNE_CFLAGS);
    fprintf(out, " * TUNE_TIME:  %s\n", tune_time);
    if (_pml_tune_others_max >= 0.0)
        fprintf(out, " * other load: %.1f CPUs (the most, on average over a tuner)%s\n",
                _pml_tune_others_max,
                (_pml_tune_others_max >= PML_TUNE_BUSY) ? "; busy machine" : "");
    fprintf(out, " */\n\n");
    fprintf(out, "#ifndef %s_TUNE_PARAMS_H\n", guard);
    fprintf(out, "#define %s_TUNE_PARAMS_H\n\n", guard);

    for (i = 0; i < pml_knobs_num; i++)
    {
        pml_knob_srcptr knob = pml_knobs + i;
        if (strcmp(knob->module, module) != 0)
            continue;
        if (!dump_all && !_pml_knob_tuned[i])
            continue;
        fprintf(out, "#ifndef %s\n# define %s ", knob->name, knob->name);
        _pml_tune_print_value(out, knob, pml_knob_get(knob));
        fprintf(out, "  /* build value ");
        _pml_tune_print_value(out, knob, knob->build_value);
        fprintf(out, " */\n#endif\n");
        count++;
    }

    /* values of the registries below this one, at tuning time: the
       staleness check compares them with the current ones */
    fprintf(out, "\n/* Lower knobs at tuning time:\n");
    for (i = 0; i < pml_knobs_num; i++)
    {
        if (strcmp(pml_knobs[i].module, module) == 0)
            break;
        fprintf(out, " * %s = ", pml_knobs[i].name);
        _pml_tune_print_value(out, pml_knobs + i, pml_knob_get(pml_knobs + i));
        fprintf(out, "\n");
    }
    fprintf(out, " */\n\n#endif\n");

    err = ferror(out);
    err |= fclose(out);
    if (!err)
        err = rename(tmp, path);
    if (err)
    {
        fprintf(stderr, "pml tune: cannot write %s\n", path);
        remove(tmp);
    }
    else
        fprintf(stderr, "pml tune: wrote %ld value%s to %s\n", (long) count,
                (count == 1) ? "" : "s", path);
    flint_free(tmp);
    return err ? 1 : 0;
}

void pml_tune_print_knobs(FILE * out, const char * module)
{
    slong i;
    for (i = 0; i < pml_knobs_num; i++)
    {
        pml_knob_srcptr knob = pml_knobs + i;
        if (module != NULL && strcmp(knob->module, module) != 0)
            continue;
        fprintf(out, "%-52s ", knob->name);
        _pml_tune_print_value(out, knob, pml_knob_get(knob));
        fprintf(out, "  [");
        _pml_tune_print_value(out, knob, knob->min);
        fprintf(out, ", ");
        _pml_tune_print_value(out, knob, knob->max);
        fprintf(out, "]%s  %s\n", (knob->flags & PML_KNOB_SWITCH) ? " switch" : "",
                knob->doc);
    }
}

void pml_tune_report(FILE * out, const char * module)
{
    slong i, count = 0;
    for (i = 0; i < pml_knobs_num; i++)
    {
        pml_knob_srcptr knob = pml_knobs + i;
        if (strcmp(knob->module, module) != 0 || _pml_knob_tuned[i] != 1)
            continue;
        fprintf(out, "  %-52s ", knob->name);
        _pml_tune_print_value(out, knob, knob->build_value);
        if (pml_knob_get(knob) == knob->build_value)
            fprintf(out, " (unchanged)");
        else
        {
            fprintf(out, " -> ");
            _pml_tune_print_value(out, knob, pml_knob_get(knob));
        }
        fprintf(out, "\n");
        count++;
    }
    if (count == 0)
        fprintf(out, "  (no knob set)\n");
    for (i = 0, count = 0; i < pml_knobs_num; i++)
        count += (strcmp(pml_knobs[i].module, module) == 0 && _pml_knob_tuned[i] == 2);
    if (count > 0)
        fprintf(out, "  and %ld values of the previous params.h, kept\n", (long) count);
}

/* Marks the knobs of `module` defined in the params.h at `path` (lines
   "# define NAME value"): a tuner that leaves them alone keeps them, so
   that running make tune again, or one tuner only, does not drop them. In
   the tuning build their variables already hold these values. */
static void _pml_tune_keep_params(const char * module, const char * path)
{
    FILE * f = fopen(path, "r");
    char line[512], name[256];

    if (f == NULL)
        return;
    while (fgets(line, sizeof(line), f) != NULL)
    {
        pml_knob_srcptr knob;
        if (sscanf(line, "# define %255s", name) != 1)
            continue;
        knob = pml_knob_find(name);
        if (knob != NULL && strcmp(knob->module, module) == 0)
            _pml_knob_tuned[knob - pml_knobs] = 2;
    }
    fclose(f);
}

slong pml_tune_check_stale(const char * path)
{
    FILE * f = fopen(path, "r");
    char line[512];
    int in_record = 0;
    slong stale = 0;

    if (f == NULL)
        return 0;

    while (fgets(line, sizeof(line), f) != NULL)
    {
        char name[256], value[64];
        double v;
        pml_knob_srcptr knob;

        if (strncmp(line, "/* Lower knobs at tuning time:", 30) == 0)
        {
            in_record = 1;
            continue;
        }
        if (!in_record)
            continue;
        if (strncmp(line, " */", 3) == 0)
            break;
        if (sscanf(line, " * %255s = %63s", name, value) != 2)
            continue;
        v = (strcmp(value, "WORD_MAX") == 0) ? (double) WORD_MAX : strtod(value, NULL);
        knob = pml_knob_find(name);
        if (knob == NULL)
        {
            fprintf(stderr, "pml tune: %s was tuned with %s = %g, a knob "
                            "that no longer exists\n", path, name, v);
            stale++;
        }
        else if (pml_knob_get(knob) != v)
        {
            fprintf(stderr, "pml tune: %s was tuned with %s = %g, now %g: "
                            "retune its module (make tune MOD=...)\n",
                    path, name, v, pml_knob_get(knob));
            stale++;
        }
    }
    fclose(f);
    return stale;
}

/*------------------------------------------------------------*/
/* driver                                                     */
/*------------------------------------------------------------*/

int pml_tune_main(int argc, char ** argv, const char * module,
                  const pml_tuner_struct * tuners, slong ntuners)
{
    pml_tune_options_struct opt;
    const char * output = NULL;
    const char * csv = NULL;
    const char * stale = NULL;
    const char * only = NULL;
    const char * cpu = NULL;
    char sizes[128];
    double maxcall;
    int dump_all = 0, list = 0, info = 0, ret;
    slong i, nrun = 0;

    opt.module = module;
    opt.time = "normal";
    opt.verbose = 0;
    opt.csv = NULL;
    opt.maxcall = 0.0;      /* unset: from the level, below */
    /* the products take up to 6 times the memory of operands and result */
    opt.mem = 2.0 * 1024 * 1024 * 1024;
    if (pml_tune_memory() > 0)
        opt.mem = FLINT_MIN(opt.mem, pml_tune_memory() / 8);

    for (i = 1; i < argc; i++)
    {
        if (strcmp(argv[i], "--output") == 0 && i + 1 < argc)
            output = argv[++i];
        else if (strcmp(argv[i], "--time") == 0 && i + 1 < argc)
            opt.time = argv[++i];
        else if (strcmp(argv[i], "--csv") == 0 && i + 1 < argc)
            csv = argv[++i];
        else if (strcmp(argv[i], "--check-stale") == 0 && i + 1 < argc)
            stale = argv[++i];
        else if (strcmp(argv[i], "--only") == 0 && i + 1 < argc)
            only = argv[++i];
        else if (strcmp(argv[i], "--cpu") == 0 && i + 1 < argc)
            cpu = argv[++i];
        else if (strcmp(argv[i], "--maxcall") == 0 && i + 1 < argc)
        {
            char * end;
            opt.maxcall = strtod(argv[++i], &end);
            if (*end != '\0' || !(opt.maxcall > 0.0))
            {
                fprintf(stderr, "pml tune: bad longest call %s (in seconds)\n", argv[i]);
                return 2;
            }
        }
        else if (strcmp(argv[i], "--mem") == 0 && i + 1 < argc)
        {
            char * end;
            const double gb = strtod(argv[++i], &end);
            if (*end != '\0' || !(gb > 0.0))
            {
                fprintf(stderr, "pml tune: bad memory bound %s (in GB)\n", argv[i]);
                return 2;
            }
            opt.mem = gb * 1024 * 1024 * 1024;
        }
        else if (strcmp(argv[i], "--info") == 0)
            info = 1;
        else if (strcmp(argv[i], "--dump-all") == 0)
            dump_all = 1;
        else if (strcmp(argv[i], "--list") == 0)
            list = 1;
        else if (strcmp(argv[i], "--verbose") == 0)
            opt.verbose = 1;
        else
        {
            fprintf(stderr, "usage: %s [--output PATH] [--time quick|normal|long] "
                            "[--csv PATH] [--only NAME] [--cpu SPEC] [--maxcall S] "
                            "[--mem GB] [--dump-all] [--list] [--info] "
                            "[--check-stale PATH] [--verbose]\n", argv[0]);
            return 2;
        }
    }

    /* the values of the build, whatever PML_TUNE_SEED has set */
    pml_knobs_reset_all();

    if (stale != NULL)
        return (pml_tune_check_stale(stale) == 0) ? 0 : 1;

    if (info)
    {
        pml_tune_cpu_info(stdout);
        return 0;
    }

    /* seconds per timing (each comparing a few variants), grid size, and
       longest call for the tables of the products */
    if (strcmp(opt.time, "quick") == 0)
        opt.budget = 0.02, opt.level = 0, maxcall = 0.05;
    else if (strcmp(opt.time, "normal") == 0)
        opt.budget = 0.1, opt.level = 1, maxcall = 0.25;
    else if (strcmp(opt.time, "long") == 0)
        opt.budget = 0.5, opt.level = 2, maxcall = 20.0;
    else
    {
        fprintf(stderr, "pml tune: unknown time %s (quick, normal or long)\n", opt.time);
        return 2;
    }

    if (opt.maxcall <= 0.0)
        opt.maxcall = maxcall;

    if (list)
    {
        pml_tune_print_knobs(stdout, module);
        return 0;
    }

    /* checked before the timings rather than after */
    if (output != NULL && !_pml_tune_can_write(output))
        return 1;

    if (csv != NULL)
    {
        opt.csv = fopen(csv, "w");
        if (opt.csv == NULL)
            fprintf(stderr, "pml tune: cannot write %s, no CSV log\n", csv);
    }

    /* the CPU: pinned only if asked */
    pml_tune_cpu_info(stderr);
    if (cpu != NULL)
    {
        if (pml_tune_cpu_select(cpu) != 0)
            return 1;
    }
    else if (pml_tune_cpu_is_hybrid())
        fprintf(stderr, "pml tune: warning: several core types and TUNE_CPU unset, so the\n"
                        "  timings may mix them; see make tune-info\n");

    if (output != NULL)
        _pml_tune_keep_params(module, output);

    for (i = 0; i < ntuners; i++)
    {
        double t = pml_tune_wtime(), others;
        pml_tune_load_struct load;
        if (only != NULL && strstr(tuners[i].name, only) == NULL)
            continue;
        nrun++;
        fprintf(stderr, "pml tune: %s: %s\n", module, tuners[i].name);
        pml_tune_csv(&opt, "# tuner,%s", tuners[i].name);
        pml_tune_load_start(&load);
        tuners[i].run(&opt);
        others = pml_tune_load_others(&load);
        fprintf(stderr, "pml tune: %s: %s done in %.1f s", module,
                tuners[i].name, pml_tune_wtime() - t);
        if (others >= 0.0)
        {
            fprintf(stderr, " (other programs: %.1f CPUs)", others);
            pml_tune_csv(&opt, "# other load,%.2f", others);
            _pml_tune_others_max = FLINT_MAX(_pml_tune_others_max, others);
        }
        fprintf(stderr, "\n");
        if (others >= PML_TUNE_BUSY)
            fprintf(stderr, "pml tune: warning: other programs kept %.1f CPUs busy on average during\n"
                            "  this tuner; they share caches, memory bandwidth and the clock budget\n"
                            "  with it, so its timings may be off: better tune an idle machine\n",
                    others);
    }

    if (opt.csv != NULL)
        fclose(opt.csv);

    if (only != NULL && nrun == 0)
        fprintf(stderr, "pml tune: warning: no tuner of %s has \"%s\" in its name\n",
                module, only);

    fprintf(stderr, "pml tune: %s, knobs set:\n", module);
    pml_tune_report(stderr, module);

    /* for the record in params.h */
    snprintf(sizes, sizeof(sizes), "%s, TUNE_MAXCALL=%g, TUNE_MEM=%.3g", opt.time,
             opt.maxcall, opt.mem / (1024.0 * 1024 * 1024));

    if (output != NULL)
        ret = pml_tune_write_params(module, output, sizes, dump_all);
    else
    {
        pml_tune_print_knobs(stdout, module);
        ret = 0;
    }
    return ret;
}

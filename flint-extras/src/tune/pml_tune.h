/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Tuning framework (make tune), for the tuning build only: this header is not
 * installed and is not used by the library as built normally.
 *
 * The knobs of each module are declared in its registry,
 * src/<module>/tune/knobs.def, one line per knob:
 *
 *     PML_KNOB(NAME, type, min, max, flags, "description")
 *
 * where NAME is the macro the code uses (its default stays where it is
 * today, under #ifndef in a private header of the module), type is slong or
 * double, and [min, max] is the range of values for which the code is
 * correct (it may be slow at the extremes). src/tune/registries.def lists
 * the registries, bottom-up.
 *
 * In the normal build, NAME is a constant: the value of the generated file
 * src/<module>/tune/params.h if `make tune` wrote one, else the default.
 * In the tuning build (-DPML_TUNE_BUILD, library objects in build/tunelib),
 * every TU is compiled with -DNAME=_pml_tune_NAME and with src/tune/vars.h,
 * so NAME reads a variable that the tuners change between timings. Hence a
 * registered knob may only appear in ordinary expressions: not in the size of
 * a static array, a case label or a static initializer (the tuning build does
 * not compile otherwise), and not in #if either, where the tuning build
 * compiles but takes it as 0, as any identifier that is not a macro. */

#ifndef PML_TUNE_H
#define PML_TUNE_H

#include <stdio.h>
#include <flint/flint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* knob flags */
#define PML_KNOB_MACHINE 1   /* machine-specific: tuned by make tune */
#define PML_KNOB_SWITCH  2   /* 0 or 1: compared, not fitted */

typedef enum
{
    PML_KNOB_TYPE_slong = 0,
    PML_KNOB_TYPE_double = 1
}
pml_knob_type_t;

typedef struct
{
    const char * name;      /* the macro name */
    const char * module;    /* the module of its registry */
    pml_knob_type_t type;
    void * var;             /* &_pml_tune_NAME */
    double build_value;     /* value of the tuning build: params.h or default */
    double min;
    double max;
    int flags;
    const char * doc;
}
pml_knob_struct;

typedef const pml_knob_struct * pml_knob_srcptr;

/* All registered knobs, in registry order (bottom-up). */
extern const pml_knob_struct pml_knobs[];
extern const slong pml_knobs_num;

/* NULL if no such knob. */
pml_knob_srcptr pml_knob_find(const char * name);

double pml_knob_get(pml_knob_srcptr knob);

/* Sets the knob, rounded for an slong knob and clamped to [min, max], and
 * marks it as tuned (written to params.h by pml_tune_write_params). */
void pml_knob_set(pml_knob_srcptr knob, double value);

/* The same without marking it, to evaluate a rule or run a routine with
 * another value; the tuner puts the former value back in the same way. */
void pml_knob_try(pml_knob_srcptr knob, double value);

/* The default of a knob for each family of machines (PML_FAMILY_DEFAULT
 * in the private headers: 0 IFMA, 1 aarch64, 2 other), and the family of
 * this build; a knob that does not depend on the family has the same
 * default for the three. */
#define PML_NUM_FAMILIES 3
extern const char * const pml_family_names[PML_NUM_FAMILIES];
extern const int pml_build_family;
double pml_knob_family_default(pml_knob_srcptr knob, int family);

/* Back to the build value, not marked as tuned. */
void pml_knob_reset(pml_knob_srcptr knob);
void pml_knobs_reset_all(void);

int pml_knob_is_tuned(pml_knob_srcptr knob);

/* Random values for check-tune: with seed 1, every knob at its minimum; with
 * seed 2, at its maximum; otherwise each knob independently at its minimum,
 * its maximum, or a random value in its range (log-uniform for wide
 * positive ranges). Deterministic in the seed. Also done at program start
 * when the environment variable PML_TUNE_SEED is set (make check-tune);
 * pml_tune_main goes back to the build values.
 * With verbose, prints the values to stderr. */
void pml_tune_randomize_knobs(ulong seed, int verbose);

/* Writes the knobs of `module` marked as tuned (all of them with dump_all)
 * to `path`, as #define overrides with a provenance comment. Returns 0 on
 * success; otherwise a former file at `path` is left as it was. */
int pml_tune_write_params(const char * module, const char * path,
                          const char * tune_time, int dump_all);

/* Prints the knobs of `module` (all modules if NULL). */
void pml_tune_print_knobs(FILE * out, const char * module);

/* Options of a tuning run, from the command line of the module driver. */
typedef struct
{
    const char * module;
    const char * time;      /* "quick", "normal" or "long" */
    double budget;          /* seconds per timing, from time */
    int level;              /* 0, 1, 2 for quick, normal, long: grid sizes */
    double maxcall;         /* TUNE_MAXCALL: the longest call, in seconds, that
                               the tuners of the product tables run */
    double mem;             /* TUNE_MEM, in bytes: no input whose operands and
                               result take more (the routines need several
                               times that) */
    int verbose;
    FILE * csv;             /* every measurement, or NULL */
}
pml_tune_options_struct;

/*------------------------------------------------------------*/
/* measurements (pml_tune_time.c)                             */
/*------------------------------------------------------------*/

/* monotonic wall-clock time, in seconds (CLOCK_MONOTONIC; on macOS
 * CLOCK_UPTIME_RAW in nanoseconds, since CLOCK_MONOTONIC ticks in
 * microseconds there), and the smallest step it shows */
double pml_tune_wtime(void);
double pml_tune_wtick(void);

typedef void (* pml_tune_fn)(void * arg);

typedef struct
{
    double time;    /* seconds per call: minimum over the timings */
    double faults;  /* page faults per call (minor + major), after warm-up */
    slong reps;     /* timings (the warm-up counts for a long call) */
}
pml_tune_timing_struct;

/* Times fns[i](args[i]) for 0 <= i < k, interleaved: one warm-up call each,
 * then rounds where each function runs in turn (short calls in batches of
 * at least 1000 clock ticks, sized from a second, warm call), at least 3
 * rounds and until `budget` seconds are spent. A call of at least
 * budget / 2 runs twice in all: its warm-up counts as a timing, then one
 * round. A call of at least PML_TUNE_ONCE seconds runs once, and a second
 * time only if another function is within 5% of the fastest and so is it. t[i]
 * receives the minimum time per call and the page faults per call (getrusage),
 * which flag timings that depend on how the allocator returns memory. */
#define PML_TUNE_ONCE 2.0
void pml_tune_time_interleaved(pml_tune_timing_struct * t, slong k,
                               const pml_tune_fn * fns, void * const * args,
                               double budget);
void pml_tune_time(pml_tune_timing_struct * t, pml_tune_fn fn, void * arg,
                   double budget);

/* the largest prime below 2^bits */
ulong pml_tune_prime(int bits);
/* a 50-bit prime with 2^44 dividing p - 1, of the size of the primes of
 * fft_small */
ulong pml_tune_fft_prime(void);

/* one line of the CSV log (printf format, no newline), if any */
void pml_tune_csv(const pml_tune_options_struct * opt, const char * fmt, ...);

/* chosen / best, 1 if best is 0 */
double pml_tune_loss(double chosen, double best);

/*------------------------------------------------------------*/
/* fit of the knobs of a rule (pml_tune_rule.c)               */
/*------------------------------------------------------------*/

/* A rule chooses, for an input ("item": dimensions, lengths, modulus, ...),
 * one of a few variants of a computation, by comparing the parameters with
 * knobs. pml_tune_rule fits these knobs together:
 *
 * 1. random items are drawn (fixed seed), and all the variants are timed;
 * 2. the knobs are fitted by coordinate descent on the sum over the items of
 *    log(time of the variant chosen / best time), the ratio capped at 16.
 *    What a variant loses against `reference`, if there is one, counts
 *    twice. The candidate values are 2^i and 3 2^i. A change has to gain
 *    significantly, given the spread of the gains over the items it affects,
 *    and a knob goes back to its build value if this does not lose
 *    significantly. The descent starts from the build values and from the
 *    defaults;
 * 3. the new values are kept, and set, if they are at least 0.5% faster on
 *    the items (geometric mean), and not slower on other random items, timed
 *    where the old and the new values choose different variants. */
#define PML_TUNE_MAXVARS 16

typedef struct
{
    const char * name;          /* one word, for the report and the CSV log */
    const char * prefix;        /* of the knobs, left out in the report */
    size_t size;                /* of an item, a plain struct */
    slong nvars;                /* at most PML_TUNE_MAXVARS */
    const char * const * vars;  /* names of the variants */
    int reference;              /* a variant that should not be made worse, or -1 */
    slong ngroups;              /* the report is per group of items; 0: one group */
    const char * const * groups;
    slong nitems[3];            /* items of the fit, by level */
    slong ncheck[3];            /* items of step 3, by level */

    /* whether the rule reads this knob; *hi is the largest value to try,
       normally knob->max */
    int (* knob)(double * hi, pml_knob_srcptr knob);
    /* draws item number i; the distribution should cover the inputs where
       the choices change, and bound the time of a call */
    void (* random)(void * item, slong i, flint_rand_t state,
                    const pml_tune_options_struct * opt);
    /* the variant chosen, by the functions of the library, at the current
       values of the knobs */
    int (* choice)(const void * item);
    /* times the variants v whose bit is set in which, into t[v]; t[v] is left
       alone (negative) where v does not apply */
    void (* time)(double * t, const void * item, unsigned which, flint_rand_t state,
                  const pml_tune_options_struct * opt);
    /* the parameters of the item, separated by commas */
    void (* label)(char * buf, size_t len, const void * item);
    /* the group of an item (unused if ngroups <= 1) */
    slong (* group)(const void * item);
}
pml_tune_rule_struct;

void pml_tune_rule(const pml_tune_rule_struct * R, const pml_tune_options_struct * opt);

/* a random integer in [a, b], log-uniform, for a >= 1 */
slong pml_tune_rand_log(flint_rand_t state, double a, double b);
/* the distance between two values of a threshold, WORD_MAX standing for
 * "never" */
double pml_tune_logdist(double a, double b);

/* The CPU (pml_tune.c, pml_tune_cpu.c). The model
 * name; whether the machine has several core types (P-cores and E-cores);
 * a description of them (make tune-info); the choice of TUNE_CPU, a CPU
 * number on Linux (sched_setaffinity), p or e on macOS (QoS class), which
 * returns 0 on success; and that choice in words, for params.h. */
void pml_tune_cpu_model(char * buf, size_t len);
int pml_tune_cpu_is_hybrid(void);
void pml_tune_cpu_info(FILE * out);
int pml_tune_cpu_select(const char * spec);
const char * pml_tune_cpu_choice(void);

/* The physical memory of the machine, in bytes, or 0 if unknown. */
double pml_tune_memory(void);

/* The load of other programs (pml_tune_cpu.c): pml_tune_load_start records
 * the busy time of the machine and the CPU time of this process;
 * pml_tune_load_others returns the number of CPUs that other programs kept
 * busy on average since then (from /proc/stat on Linux, host_statistics on
 * macOS), or -1 if unknown. make tune warns from PML_TUNE_BUSY CPUs on. */
typedef struct
{
    double wall;        /* pml_tune_wtime() */
    double machine;     /* busy time of all the CPUs, seconds, or -1 */
    double self;        /* CPU time of this process, seconds */
}
pml_tune_load_struct;

#define PML_TUNE_BUSY 1.0

void pml_tune_load_start(pml_tune_load_struct * load);
double pml_tune_load_others(const pml_tune_load_struct * load);

/* Prints the knobs of `module` set by the tuners, with their build value. */
void pml_tune_report(FILE * out, const char * module);

/* Compares the values of the lower knobs recorded in the params.h at `path`
 * with their current values; prints a warning for each difference and
 * returns their number (0 if the file has no record). */
slong pml_tune_check_stale(const char * path);

typedef void (* pml_tuner_fn)(const pml_tune_options_struct * opt);

typedef struct
{
    const char * name;
    pml_tuner_fn run;
}
pml_tuner_struct;

/* Main function of a module driver src/<module>/tune/main.c: runs the
 * tuners in order (each one sees the values set by those before it), then
 * writes params.h, with the values it already held that no tuner of this
 * run has set. Command line:
 *     --output PATH    file to write (default: none, the values are printed)
 *     --time T         quick, normal or long (default: normal)
 *     --csv PATH       log every measurement there
 *     --only NAME      run only the tuners whose name contains NAME
 *     --maxcall S      the longest call, in seconds, that the tuners of the
 *                      product tables run (default: 0.05, 0.25, 20 for
 *                      quick, normal, long)
 *     --mem GB         no input whose operands and result take more
 *                      (default: 2, or less so that it is at most an eighth
 *                      of the memory of the machine)
 *     --cpu SPEC       run on one CPU (TUNE_CPU): a number on Linux, p or
 *                      e on macOS; by default nothing is pinned
 *     --info           print the CPUs and their core types, and exit
 *     --dump-all       write every knob of the module, tuned or not
 *     --list           print the knobs and exit
 *     --check-stale P  compare the record of lower knobs in the params.h
 *                      at P with the current values, and exit
 *     --verbose        */
int pml_tune_main(int argc, char ** argv, const char * module,
                  const pml_tuner_struct * tuners, slong ntuners);

#ifdef __cplusplus
}
#endif

#endif /* PML_TUNE_H */

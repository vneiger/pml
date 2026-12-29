---
title: Tuning PML for one machine
summary: The command `make tune`, which measures the thresholds between algorithms on your machine.
order: 3
---

PML chooses between algorithms with thresholds ("knobs") measured on a few
machines. `make tune` measures them on yours and writes them where the next
`make` compiles them in.

```
make tune                     # every module that has tuners, bottom-up
make tune MOD=nmod_poly_mat_extra TUNE_TIME=quick    # quick, normal or long
make tune MOD=nmod_poly_mat_extra TUNE_ONLY=products # only the matching tuners
make tune TUNE_ONLY=table TUNE_MAXCALL=60   # tables of the products, calls up to 60 s
make && make check            # rebuild with the tuned values
make tune-reset [MOD=...]     # back to the defaults
make tune-check               # warn if a params.h was tuned on other lower values
make tune-info                # the CPUs and their core types, for TUNE_CPU
make check-tune [MOD=...]     # tests with the knobs at extreme and random values
```

`TUNE_TIME` sets the time given to each measurement: `quick`, `normal` (the
default) or `long` (five times normal). With the tuners of this version, make
tune takes about 5 minutes with `quick` and 35 minutes with `normal`.
Each run also writes `build/<module>/tune/measurements.csv`, every
timing it made, and ends with a report of the knobs it set (old and new
values). The values of the previous `params.h` that no tuner of the run sets
are kept, so a second run, or a run of one tuner with `TUNE_ONLY`, does not
drop them. A run that is interrupted or fails leaves this file as it was.

## Tables of the matrix products {#tables}

The tables of the matrix products come from square matrices of dimension 6
to 1024, each dimension up to the length where one call takes `TUNE_MAXCALL`
seconds: 0.05, 0.25 or 20 by default (`quick`, `normal`, `long`). Above
dimension 32, 64 or 128, and for the longest lengths, there is one length per
octave, and a routine predicted 1.5 times slower than another one is not run.
The thresholds that no timed product can decide keep their defaults; the
report gives the longest length timed for each dimension. `TUNE_MEM=GB`
bounds the size of the operands and the result (default: 2, or an eighth of
the memory of the machine if that is less); the routines use 3 to 6 times
that. `TUNE_ONLY=table` runs these two tuners only.

## Conditions of the measurements {#conditions}

On a processor with several core types (P-cores and E-cores: Apple M
series, Intel from Alder Lake on), two routines timed in turn may run on
different types. Nothing is pinned by default; `make tune-info` lists the
CPUs and their types, and `TUNE_CPU=n` runs make tune on CPU n (Linux,
`sched_setaffinity`). macOS cannot run a thread on a given CPU: there
`TUNE_CPU=p` sets the QoS class user-interactive (P-cores by preference) and
`TUNE_CPU=e` the class background (E-cores only). `params.h` records the
choice, and make tune warns on such a machine when `TUNE_CPU` is unset.

Other programs running at the same time share the caches, the memory
bandwidth and the clock budget with the tuner. After each tuner, make tune
prints how many CPUs they kept busy on average (from `/proc/stat` on Linux,
`host_statistics` on macOS) and warns from one CPU on; `params.h` records
the largest value. Tune an idle machine.

The values of the thresholds given in this documentation are the defaults.
Currently, `make tune` has tuners for the products, the power series solutions
and the divisions; it leaves the other thresholds at their defaults. How
the values are stored, and how to write a tuner, is described in
`src/tune/README.md`.

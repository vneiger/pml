/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Core types, and the CPU the tuner runs on (make tune-info, TUNE_CPU).
 * On a hybrid processor (P-cores and E-cores) two routines
 * timed in turn may run on different core types; nothing is pinned unless
 * TUNE_CPU is given.
 *
 * Linux: the core types come from the perf devices of Intel hybrid
 * processors, /sys/devices/cpu_core/cpus and /sys/devices/cpu_atom/cpus,
 * or else from /sys/devices/system/cpu/cpuN/cpu_capacity (ARM big.LITTLE);
 * TUNE_CPU=n pins the tuner to CPU n with sched_setaffinity. The
 * environment variable PML_TUNE_SYSFS replaces /sys, for testing.
 *
 * macOS: the core types come from sysctl hw.nperflevels and
 * hw.perflevelN.*; a thread cannot be pinned to a CPU, so TUNE_CPU=p or e
 * sets its QoS class: user-interactive runs it on P-cores by preference,
 * background keeps it on E-cores.
 *
 * Also the load of other programs during a tuner, from the busy time of all
 * the CPUs (/proc/stat on Linux, host_statistics on macOS) minus the CPU
 * time of this process: make tune warns when other programs kept a CPU or
 * more busy, since they share caches, memory bandwidth and the clock budget
 * with the tuner. And the memory of the machine. */

#if defined(__linux__)
# define _GNU_SOURCE        /* sched_setaffinity, sched_getcpu, CPU_SET */
#elif defined(__APPLE__)
# define _DARWIN_C_SOURCE   /* pthread_set_qos_class_self_np, also with -std=c11 */
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <sys/resource.h>

#if defined(__linux__)
# include <sched.h>
# include <unistd.h>
#elif defined(__APPLE__)
# include <mach/mach.h>
# include <pthread.h>
# include <sys/qos.h>
# include <sys/types.h>
# include <sys/sysctl.h>
# include <unistd.h>
#endif

#include "tune/pml_tune.h"

/* what params.h records: set by pml_tune_cpu_select */
static char _pml_tune_cpu_desc[192] = "not chosen (TUNE_CPU unset)";

const char * pml_tune_cpu_choice(void)
{
    return _pml_tune_cpu_desc;
}

double pml_tune_memory(void)
{
#if defined(_SC_PHYS_PAGES) && defined(_SC_PAGESIZE)
    const long pages = sysconf(_SC_PHYS_PAGES), size = sysconf(_SC_PAGESIZE);
    if (pages > 0 && size > 0)
        return (double) pages * (double) size;
#endif
    return 0.0;
}

#if defined(__linux__)

static const char * _pml_tune_sysfs(void)
{
    const char * root = getenv("PML_TUNE_SYSFS");
    return (root != NULL && root[0] != '\0') ? root : "/sys";
}

/* the first line of a file of /sys (under PML_TUNE_SYSFS), 0 if absent */
static int _pml_tune_sys_read(const char * rel, char * buf, size_t len)
{
    char path[512];
    FILE * f;

    snprintf(path, sizeof(path), "%s/%s", _pml_tune_sysfs(), rel);
    f = fopen(path, "r");
    if (f == NULL)
        return 0;
    if (fgets(buf, (int) len, f) == NULL)
        buf[0] = '\0';
    fclose(f);
    buf[strcspn(buf, "\n")] = '\0';
    return 1;
}

/* whether cpu is in a list such as "0-15,32-47" */
static int _pml_tune_cpulist_has(const char * list, long cpu)
{
    const char * p = list;

    while (*p != '\0')
    {
        char * end;
        long a = strtol(p, &end, 10), b;
        if (end == p)
            return 0;
        b = a;
        p = end;
        if (*p == '-')
        {
            b = strtol(p + 1, &end, 10);
            p = end;
        }
        if (a <= cpu && cpu <= b)
            return 1;
        if (*p == ',')
            p++;
        else if (*p != '\0')
            return 0;
    }
    return 0;
}

/* Intel hybrid: the lists of P-cores and E-cores, 1 if both exist */
static int _pml_tune_intel_hybrid(char * pcores, char * ecores, size_t len)
{
    return _pml_tune_sys_read("devices/cpu_core/cpus", pcores, len)
           && _pml_tune_sys_read("devices/cpu_atom/cpus", ecores, len);
}

/* the capacity of a CPU (ARM big.LITTLE), -1 if not given */
static long _pml_tune_capacity(long cpu)
{
    char rel[128], buf[64];
    snprintf(rel, sizeof(rel), "devices/system/cpu/cpu%ld/cpu_capacity", cpu);
    return _pml_tune_sys_read(rel, buf, sizeof(buf)) ? strtol(buf, NULL, 10) : -1;
}

/* the type of a CPU in words, "" if the machine has a single type */
static void _pml_tune_core_type(long cpu, char * buf, size_t len)
{
    char pcores[256], ecores[256];
    long c;

    buf[0] = '\0';
    if (_pml_tune_intel_hybrid(pcores, ecores, sizeof(pcores)))
    {
        if (_pml_tune_cpulist_has(pcores, cpu))
            snprintf(buf, len, "P-core");
        else if (_pml_tune_cpulist_has(ecores, cpu))
            snprintf(buf, len, "E-core");
        return;
    }
    c = _pml_tune_capacity(cpu);
    if (c >= 0 && pml_tune_cpu_is_hybrid())
        snprintf(buf, len, "capacity %ld", c);
}

int pml_tune_cpu_is_hybrid(void)
{
    char pcores[256], ecores[256];
    long n = sysconf(_SC_NPROCESSORS_CONF), cpu, first = -1;

    if (_pml_tune_intel_hybrid(pcores, ecores, sizeof(pcores)))
        return 1;
    for (cpu = 0; cpu < n; cpu++)
    {
        long c = _pml_tune_capacity(cpu);
        if (c < 0)
            return 0;
        if (first < 0)
            first = c;
        else if (c != first)
            return 1;
    }
    return 0;
}

void pml_tune_cpu_info(FILE * out)
{
    char model[256], pcores[256], ecores[256];
    long n = sysconf(_SC_NPROCESSORS_CONF), cpu;
    cpu_set_t set;

    pml_tune_cpu_model(model, sizeof(model));
    fprintf(out, "pml tune: %s, %ld logical CPUs\n", model, n);

    if (_pml_tune_intel_hybrid(pcores, ecores, sizeof(pcores)))
    {
        fprintf(out, "  P-cores (cpu_core): %s\n", pcores);
        fprintf(out, "  E-cores (cpu_atom): %s\n", ecores);
    }
    else if (pml_tune_cpu_is_hybrid())
    {
        /* one line per capacity, in order of first appearance */
        long done[64];
        int ndone = 0, k;
        for (cpu = 0; cpu < n; cpu++)
        {
            long c = _pml_tune_capacity(cpu), d;
            int seen = 0;
            for (k = 0; k < ndone; k++)
                seen |= (done[k] == c);
            if (seen || ndone == 64)
                continue;
            done[ndone++] = c;
            fprintf(out, "  capacity %ld:", c);
            for (d = cpu; d < n; d++)
                if (_pml_tune_capacity(d) == c)
                    fprintf(out, " %ld", d);
            fprintf(out, "\n");
        }
    }
    else
        fprintf(out, "  one core type\n");

    if (sched_getaffinity(0, sizeof(set), &set) == 0)
    {
        fprintf(out, "  allowed for this process:");
        for (cpu = 0; cpu < n && cpu < CPU_SETSIZE; cpu++)
            if (CPU_ISSET(cpu, &set))
                fprintf(out, " %ld", cpu);
        fprintf(out, "\n");
    }

    if (pml_tune_cpu_is_hybrid())
        fprintf(out, "  Several core types: make tune may time routines on different types;\n"
                     "  TUNE_CPU=<number> runs it on one CPU (a P-core unless you want the\n"
                     "  values of the E-cores).\n");
    else
        fprintf(out, "  TUNE_CPU=<number> runs make tune on one CPU (optional).\n");
}

int pml_tune_cpu_select(const char * spec)
{
    char * end;
    long cpu = strtol(spec, &end, 10);
    char type[64];
    cpu_set_t set;

    if (end == spec || *end != '\0' || cpu < 0 || cpu >= CPU_SETSIZE)
    {
        fprintf(stderr, "pml tune: TUNE_CPU=%s: a CPU number is expected (make tune-info lists them)\n", spec);
        return 1;
    }
    CPU_ZERO(&set);
    CPU_SET(cpu, &set);
    if (sched_setaffinity(0, sizeof(set), &set) != 0)
    {
        fprintf(stderr, "pml tune: TUNE_CPU=%ld: cannot run on this CPU (make tune-info lists the allowed ones)\n", cpu);
        return 1;
    }
    _pml_tune_core_type(cpu, type, sizeof(type));
    snprintf(_pml_tune_cpu_desc, sizeof(_pml_tune_cpu_desc), "CPU %ld%s%s (TUNE_CPU=%ld)",
             cpu, type[0] ? ", " : "", type, cpu);
    fprintf(stderr, "pml tune: running on CPU %ld%s%s (now on CPU %d)\n", cpu,
            type[0] ? ", " : "", type, sched_getcpu());
    return 0;
}

#elif defined(__APPLE__)

static int _pml_tune_sysctl_int(const char * name, int * v)
{
    size_t n = sizeof(*v);
    return sysctlbyname(name, v, &n, NULL, 0) == 0;
}

int pml_tune_cpu_is_hybrid(void)
{
    int levels = 1;
    return _pml_tune_sysctl_int("hw.nperflevels", &levels) && levels > 1;
}

void pml_tune_cpu_info(FILE * out)
{
    char model[256];
    int n = 0, levels = 1, l;

    pml_tune_cpu_model(model, sizeof(model));
    _pml_tune_sysctl_int("hw.logicalcpu", &n);
    fprintf(out, "pml tune: %s, %d logical CPUs\n", model, n);
    if (_pml_tune_sysctl_int("hw.nperflevels", &levels) && levels > 1)
    {
        for (l = 0; l < levels; l++)
        {
            char key[64], name[64];
            size_t len = sizeof(name);
            int cpus = 0;
            snprintf(key, sizeof(key), "hw.perflevel%d.name", l);
            if (sysctlbyname(key, name, &len, NULL, 0) != 0)
                snprintf(name, sizeof(name), "level %d", l);
            snprintf(key, sizeof(key), "hw.perflevel%d.logicalcpu", l);
            _pml_tune_sysctl_int(key, &cpus);
            fprintf(out, "  perflevel%d (%s): %d CPUs\n", l, name, cpus);
        }
        fprintf(out, "  Several core types: make tune may time routines on different types.\n"
                     "  macOS cannot run a thread on a given CPU: TUNE_CPU=p sets the QoS class\n"
                     "  user-interactive (P-cores by preference), TUNE_CPU=e the class\n"
                     "  background (E-cores only).\n");
    }
    else
        fprintf(out, "  one core type\n");
}

int pml_tune_cpu_select(const char * spec)
{
    qos_class_t qos;
    const char * what;

    if (strcmp(spec, "p") == 0 || strcmp(spec, "P") == 0)
    {
        qos = QOS_CLASS_USER_INTERACTIVE;
        what = "P-cores by preference (TUNE_CPU=p, QoS user-interactive)";
    }
    else if (strcmp(spec, "e") == 0 || strcmp(spec, "E") == 0)
    {
        qos = QOS_CLASS_BACKGROUND;
        what = "E-cores (TUNE_CPU=e, QoS background)";
    }
    else
    {
        fprintf(stderr, "pml tune: TUNE_CPU=%s: on macOS, p or e is expected\n", spec);
        return 1;
    }
    if (pthread_set_qos_class_self_np(qos, 0) != 0)
    {
        fprintf(stderr, "pml tune: TUNE_CPU=%s: cannot set the QoS class\n", spec);
        return 1;
    }
    snprintf(_pml_tune_cpu_desc, sizeof(_pml_tune_cpu_desc), "%s", what);
    fprintf(stderr, "pml tune: running on %s\n", what);
    return 0;
}

#else

int pml_tune_cpu_is_hybrid(void)
{
    return 0;
}

void pml_tune_cpu_info(FILE * out)
{
    char model[256];
    pml_tune_cpu_model(model, sizeof(model));
    fprintf(out, "pml tune: %s\n  core types unknown on this system; TUNE_CPU is not supported\n",
            model);
}

int pml_tune_cpu_select(const char * spec)
{
    fprintf(stderr, "pml tune: TUNE_CPU=%s is not supported on this system\n", spec);
    return 1;
}

#endif

/*------------------------------------------------------------*/
/* load of other programs                                     */
/*------------------------------------------------------------*/

/* the busy time, in seconds, of all the CPUs of the machine since boot, or
   -1 if unknown */
static double _pml_tune_machine_busy(void)
{
#if defined(__linux__)
    unsigned long long v[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    long hz = sysconf(_SC_CLK_TCK);
    FILE * f = fopen("/proc/stat", "r");
    int n;
    if (f == NULL)
        return -1.0;
    /* user nice system idle iowait irq softirq steal */
    n = fscanf(f, "cpu %llu %llu %llu %llu %llu %llu %llu %llu",
               v, v + 1, v + 2, v + 3, v + 4, v + 5, v + 6, v + 7);
    fclose(f);
    if (n < 4 || hz <= 0)
        return -1.0;
    return (double) (v[0] + v[1] + v[2] + v[5] + v[6] + v[7]) / (double) hz;
#elif defined(__APPLE__)
    host_cpu_load_info_data_t info;
    mach_msg_type_number_t count = HOST_CPU_LOAD_INFO_COUNT;
    long hz = sysconf(_SC_CLK_TCK);
    if (host_statistics(mach_host_self(), HOST_CPU_LOAD_INFO,
                        (host_info_t) &info, &count) != KERN_SUCCESS || hz <= 0)
        return -1.0;
    return (double) ((unsigned long long) info.cpu_ticks[CPU_STATE_USER]
                     + info.cpu_ticks[CPU_STATE_SYSTEM]
                     + info.cpu_ticks[CPU_STATE_NICE]) / (double) hz;
#else
    return -1.0;
#endif
}

static double _pml_tune_self_cpu(void)
{
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return (double) ru.ru_utime.tv_sec + 1e-6 * (double) ru.ru_utime.tv_usec
         + (double) ru.ru_stime.tv_sec + 1e-6 * (double) ru.ru_stime.tv_usec;
}

void pml_tune_load_start(pml_tune_load_struct * load)
{
    load->wall = pml_tune_wtime();
    load->machine = _pml_tune_machine_busy();
    load->self = _pml_tune_self_cpu();
}

double pml_tune_load_others(const pml_tune_load_struct * load)
{
    double wall = pml_tune_wtime() - load->wall;
    double machine = _pml_tune_machine_busy();
    double others;
    if (load->machine < 0.0 || machine < 0.0 || wall <= 0.0)
        return -1.0;
    others = (machine - load->machine - (_pml_tune_self_cpu() - load->self)) / wall;
    return (others > 0.0) ? others : 0.0;
}

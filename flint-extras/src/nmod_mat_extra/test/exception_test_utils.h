/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_MAT_EXTRA_EXCEPTION_TEST_UTILS_H
#define NMOD_MAT_EXTRA_EXCEPTION_TEST_UTILS_H

#include <setjmp.h>
#include <stdarg.h>
#include <string.h>
#include <flint/flint.h>

#if defined(__SANITIZE_ADDRESS__)
# define _MKT_ASAN 1
#elif defined(__has_feature)
# if __has_feature(address_sanitizer)
#  define _MKT_ASAN 1
# endif
#endif
#ifdef _MKT_ASAN
/* from <sanitizer/lsan_interface.h> */
void __lsan_disable(void);
void __lsan_enable(void);
# define _MKT_LSAN_DISABLE __lsan_disable()
# define _MKT_LSAN_ENABLE __lsan_enable()
#else
# define _MKT_LSAN_DISABLE
# define _MKT_LSAN_ENABLE
#endif

/*
    Expected exceptions: flint_throw calls the handler installed by
    flint_set_throw, which may jump back with longjmp (see FLINT's
    documentation of flint_set_throw). _mkt_throw does so when armed by
    _MKT_CATCH, recording the kind and the message of the exception, and
    otherwise prints the message and aborts, as the default handler does;
    it is installed by the tests which expect exceptions (FLINT cannot
    restore its default handler).
*/
static jmp_buf _mkt_env;
static int _mkt_armed = 0;
static flint_err_t _mkt_exc;
static char _mkt_msg[256];

static void
_mkt_throw(flint_err_t exc, const char * msg, va_list ap)
{
    if (!_mkt_armed)
    {
        flint_printf("FLINT exception:\n    ");
        flint_vprintf(msg, ap);
        va_end(ap);
        flint_abort();
    }
    _mkt_armed = 0;
    _mkt_exc = exc;
    flint_vsnprintf(_mkt_msg, sizeof(_mkt_msg), msg, ap);
    va_end(ap);
    longjmp(_mkt_env, 1);
}

/* runs the statement stmt; thrown is set to 1 if it raised an exception,
   to 0 otherwise */
#define _MKT_CATCH(thrown, stmt)                \
    do                                          \
    {                                           \
        _mkt_armed = 1;                         \
        if (setjmp(_mkt_env) == 0)              \
        {                                       \
            stmt;                               \
            _mkt_armed = 0;                     \
            (thrown) = 0;                       \
        }                                       \
        else                                    \
            (thrown) = 1;                       \
    }                                           \
    while (0)

/* runs stmt, which must raise an exception FLINT_ERROR whose message contains
   word; otherwise, the test fails */
#define _MKT_CHECK_THROWS(stmt, word)                                         \
    do                                                                        \
    {                                                                         \
        int _thrown;                                                          \
        _MKT_CATCH(_thrown, stmt);                                            \
        if (!_thrown)                                                         \
            TEST_FUNCTION_FAIL("no exception (%s): %s\n", word, #stmt);       \
        if (_mkt_exc != FLINT_ERROR || strstr(_mkt_msg, word) == NULL)        \
            TEST_FUNCTION_FAIL("another exception was expected (%s): %s\n%s\n", \
                               word, #stmt, _mkt_msg);                        \
    }                                                                         \
    while (0)

/* same, for a call which does not release its memory before the exception:
   without leak detection, if the compilation is with AddressSanitizer */
#define _MKT_CHECK_THROWS_LEAKS(stmt, word)     \
    do                                          \
    {                                           \
        _MKT_LSAN_DISABLE;                      \
        _MKT_CHECK_THROWS(stmt, word);          \
        _MKT_LSAN_ENABLE;                       \
    }                                           \
    while (0)

#endif

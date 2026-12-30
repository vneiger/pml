/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef MODULE_ORDERING_H
#define MODULE_ORDERING_H

#ifdef __cplusplus
extern "C" {
#endif

/* kind of module ordering */
typedef enum
{
    MOD_ORD_TOP,    /* term over position, possibly with shifts (Schreyer order) */
    MOD_ORD_POT     /* position over term */
}
module_ordering_t;

#ifdef __cplusplus
}
#endif

#endif /* MODULE_ORDERING_H */

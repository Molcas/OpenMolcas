/***********************************************************************
* This file is part of OpenMolcas.                                     *
*                                                                      *
* OpenMolcas is free software; you can redistribute it and/or modify   *
* it under the terms of the GNU Lesser General Public License, v. 2.1. *
* OpenMolcas is distributed in the hope that it will be useful, but it *
* is provided "as is" and without any express or implied warranties.   *
* For more details see the full text of the license in the file        *
* LICENSE or in <http://www.gnu.org/licenses/>.                        *
*                                                                      *
* Copyright (C) 2026, Vladislav Kochetov                               *
***********************************************************************/

#include <stdio.h>
#include <stdlib.h>

void molcas_emit_file_entry(int base, const char *filename, int found)
{
    if (!found) {
        puts("NOTFOUND");
        return;
    }

    printf("%d\t%s\n", base, filename);
}

void molcas_filemap_usage_error(void)
{
    fputs("Usage: molcas_filemap.exe MODULE SHORTNAME\n", stderr);
    exit(EXIT_FAILURE);
}

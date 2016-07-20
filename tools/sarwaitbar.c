/*
** sarwaitbar.c: wrapper for waitbar outputs in CLI
**
** This file is part of NL-SAR Toolbox version 0.8.
**
** Copyright Charles-Alban Deledalle (2016)
** Email charles-alban.deledalle@math.u-bordeaux.fr
**
** This software is a computer program whose purpose is to provide a
** suite of tools to manipulate SAR images.
**
** This software is governed by the CeCILL license under French law and
** abiding by the rules of distribution of free software. You can use,
** modify and/ or redistribute the software under the terms of the CeCILL
** license as circulated by CEA, CNRS and INRIA at the following URL
** "http://www.cecill.info".
**
** As a counterpart to the access to the source code and rights to copy,
** modify and redistribute granted by the license, users are provided only
** with a limited warranty and the software's author, the holder of the
** economic rights, and the successive licensors have only limited
** liability.
**
** In this respect, the user's attention is drawn to the risks associated
** with loading, using, modifying and/or developing or reproducing the
** software by the user in light of its specific status of free software,
** that may mean that it is complicated to manipulate, and that also
** therefore means that it is reserved for developers and experienced
** professionals having in-depth computer knowledge. Users are therefore
** encouraged to load and test the software's suitability as regards their
** requirements in conditions enabling the security of their systems and/or
** data to be ensured and, more generally, to use and operate it in the
** same conditions as regards security.
**
** The fact that you are presently reading this means that you have had
** knowledge of the CeCILL license and that you accept its terms.
**
**
** Started on  Wed Jul 24 14:44:11 2013 Charles-Alban Deledalle
** Last update Tue Jul 19 18:51:05 2016 Charles-Alban Deledalle
*/

#include <stdlib.h>
#include "tools/sarwaitbar.h"
#include "tools/sarprintf.h"

void* sarwaitbar_std_open(void)
{
  int* init_time;
  init_time = malloc(sizeof(int));
  *init_time = time(NULL);
  return init_time;
}

int sarwaitbar_std_update(void* init_time, int percent)
{
  float spent_time = time(NULL) - * (int*) init_time;
  float remaining_time = spent_time / percent * (100. - percent);
  sarprintf_std_ret("|%.*s%.*s| %00d%% ",
		percent / 2,         "==================================================",
		(50 - percent / 2),  "                                                  ",
		percent);
  if (spent_time > 7)
    sarprintf_std("  (remaining time %d secs)          ", (int) remaining_time);
  return 0;
}

int sarwaitbar_std_close(void* handle)
{
  free(handle);
  return sarprintf_std_ret("|==================================================| 100%%\n") < 0;
}

#ifndef MATLAB_MEX_FILE
void* (*sarwaitbar_open)(void) = &sarwaitbar_std_open;
int   (*sarwaitbar_update)(void*, int percent) = &sarwaitbar_std_update;
int   (*sarwaitbar_close)(void*) = &sarwaitbar_std_close;
#endif

/*
** sardiagload.h: diagonal loading
**
** This file is part of NL-SAR Toolbox version 0.9.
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
** Started on  Wed Jul 24 15:41:09 2013 Charles-Alban Deledalle
** Last update Fri Jul 22 13:29:38 2016 Charles-Alban Deledalle
*/

#include <stdlib.h>
#include <math.h>
#include "data/sardata.h"
#include "tools/mathtools.h"
#include "algos/carfilter/carfilter.h"

#ifdef DIAG_LOAD_CST

sardata* sardiagload(const sardata* in, sardata* out, float L)
{
  int M = in->M;
  int N = in->N;
  int D = in->D;
  int i, j, k, l;

  out = sardata_realloc_size(out, M, N, D);
  out = sardata_copy(in, out);
  if (L < D)
    {
      for (i = 0; i < M; ++i)
	for (j = 0; j < N; ++j)
	  {
	    for (k = 0; k < D; ++k)
	      for (l = 0; l < D; ++l)
		if (k != l)
		  SARDATA_ACCESS(out, i, j, k, l)
		     *= powf(L / (float) D, 1.0/3.0);
	  }
    }
  return out;
}

#else

sardata* sardiagload(const sardata* in, sardata* out, float L)
{
  int M = in->M;
  int N = in->N;
  int D = in->D;
  int i, j, k, l;
  sardata* tmp;

  out = sardata_realloc_size(out, M, N, D);
  out = sardata_copy(in, out);
  if (L < D)
    {
      tmp = sargausscar(in, NULL, 2);
      for (i = 0; i < M; ++i)
	for (j = 0; j < N; ++j)
	  {
	    for (k = 0; k < D; ++k)
	      for (l = 0; l < D; ++l)
		SARDATA_ACCESS(out, i, j, k, l) *=
		  fabsf(SARDATA_ACCESS(tmp, i, j, k, l) /
			sqrtf(SARDATA_ACCESS(tmp, i, j, k, k) *
			      SARDATA_ACCESS(tmp, i, j, l, l)));
	  }
      sardata_free(tmp);
    }
  return out;
}

#endif

/*
** nlsar.c: implementation of the NL-SAR filter
**
** This file is part of NL-SAR Toolbox version 0.7.
**
** Copyright Charles-Alban Deledalle (2015)
** Email charles-alban.deledalle@math.u-bordeaux1.fr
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
** Started on  Wed Jul 24 15:46:54 2013 Charles-Alban Deledalle
** Last update Fri Jun 19 16:40:28 2015 Charles-Alban Deledalle
*/

#include <stdlib.h>
#include <string.h>
#include <stdarg.h>
#include <math.h>
#include <complex.h>
#include <time.h>
#include <fftw3.h>
#ifdef OMP
# include <omp.h>
#endif //!OMP
#include "tools/sarprintf.h"
#include "tools/sarwaitbar.h"
#include "data/sardata.h"
#include "tools/sarerror.h"
#include "tools/mathtools.h"
#include "tools/matrixtools.h"
#include "algos/carfilter/carfilter.h"
#include "algos/noisegen/noisegen.h"
#include "sarsim.h"
#include "spirale.h"
#include "sarsimstats.h"
#include "nlsar.h"
#include "phi.h"

static fltdata* getweights_core(const sardata*			input,
				fltdata*			outweights,
				const sarsimstats* const	stats,
				int				x,
				int				y,
				int hW, int hP, int S)
{
  sardata*	binput;
  sardata*	stack;
  sarsimdata*	inputsarsim;
  int M = input->M;
  int N = input->N;
  int D = input->D;
  int W, l;
  int i, j;
  int k, r;
  int dx, dy, x_dx, y_dy;
  float d, w;
  float span;
  float sum_w;
  float sum_w2;
  float* sum_wspan;
  float* sum_wspan2;
  float       			L = stats->L;

  k = (hP-stats->hPmin)/stats->hR;

  { // Allocations
    binput = sardata_dup(input);
    if (S)
      binput = sargausscar(input, binput, S);
    if (!(inputsarsim = sarsim_glrwishart.create(L, binput)))
      return NULL;
    sardata_free(binput);
    if (!(stack = sardata_calloc_size(1, 1, D)))
      {
	sarerror_perror();
	return NULL;
      }
    if (!(sum_wspan  = calloc(D, sizeof(float))) ||
	!(sum_wspan2 = calloc(D, sizeof(float))))
      {
	sarerror_perror();
	return NULL;
      }
  }
  {
    // Central pixel
    w = 1;
    for (i = 0; i < D; ++i)
      for (j = 0; j < D; ++j)
	SARDATA_ACCESS(stack, 0, 0, i, j) =
	  w * SARDATA_ACCESS(input, 0, 0, i, j);
    sum_w = w;
    sum_w2= w * w;
    for (i = 0; i < D; ++i)
      {
	span = SARDATA_ACCESS(input, x, y, i, i);
	sum_wspan[i] = w * span;
	sum_wspan2[i] = w * span * span;
      }
    for (i = 0; i < 2*hW+1; ++i)
      for (j = 0; j < 2*hW+1; ++j)
	FLTDATA_ACCESS(outweights, i, j, 0) = 0;
    FLTDATA_ACCESS(outweights, hW, hW , 0) = 1;

    // Other pixels
    W = stats->spirale_lengths[hW];
    if (stats->hR > 1)
      r = 1;
    else
      r = 0;
    for (l = 0; l < W-1; ++l)//l += stats->hR*stats->hR+r)
      {
	r *= -1;

	dx = stats->spirale_shifts[l+1][0];
	dy = stats->spirale_shifts[l+1][1];

	x_dx = MOD(x + dx, M);
	y_dy = MOD(y + dy, N);

	// Extract weights for current patch size
	d = 0;
	for (i = -hP; i <= hP; ++i)
	  for (j = -hP; j <= hP; ++j)
	    d +=
	      sarsim_glrwishart.lsarsim(D, L,
					SARSIMDATA_ACCESS(inputsarsim,
							  MOD(x + i, M), MOD(y + j, N)),
					SARSIMDATA_ACCESS(inputsarsim,
							  MOD(x_dx + i, M), MOD(y_dy + j, N)));
	d /= (2*hP+1) * (2*hP+1);
	w = phi(d, SARSIMSTATS_ACCESS(stats, S, k, l));

	// Accumulation
	for (i = 0; i < D; ++i)
	  for (j = 0; j < D; ++j)
	    SARDATA_ACCESS(stack, 0, 0, i, j) +=
	      w * SARDATA_ACCESS(input, x_dx, y_dy, i, j);
	sum_w += w;
	sum_w2 += w * w;
	for (i = 0; i < D; ++i)
	  {
	    span = SARDATA_ACCESS(input, x_dx, y_dy, i, i);
	    sum_wspan[i] += w * span;
	    sum_wspan2[i] += w * span * span;
	  }
	FLTDATA_ACCESS(outweights, hW + dx, hW + dy, 0) = w;
      }
  }
  sardata_free(stack);
  free(sum_wspan);
  free(sum_wspan2);
  sarsim_glrwishart.free(inputsarsim);
  return outweights;
}

fltdata* sargetweights(const sardata* input,
		       fltdata* outweights,
		       const sarsimstats* const		stats,
		       int x, int y,
		       int hW, int hP, int S)
{
  outweights = fltdata_realloc_size(outweights, 2*hW+1, 2*hW+1, 1);
  outweights = getweights_core(input, outweights, stats, x, y, hW, hP, S);

  if (!outweights)
    {
      sarerror_msg_msg("Cannot compute the weights");
      return NULL;
    }

  return outweights;
}

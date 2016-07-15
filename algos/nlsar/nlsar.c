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
** Last update Wed Jul 22 14:28:02 2015 Charles-Alban Deledalle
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
#include "sarsimstats.h"
#include "nlsar.h"
#include "spirale.h"
#include "phi.h"

#define OFFSET(s, k, x, y)			((s)*(M*N*K)+(k)*(M*N)+(x)*N+(y))
#define DIFF_OFFSET(s)				((s) * (Mext * Next))

static sardata* nlsar_core(const sardata*		input,
			   sardata*			output,
			   const sarsimstats* const	stats,
			   int				verbose,
			   fltdata*       		outlook,
			   fltdata*       		outhW,
			   fltdata*       		outhP,
			   fltdata*       		outS,
			   int*				gl_cpt,
			   int				nb_windows)
{
  sardata*	binput;
  sardata**	stack;
  sarsimdata**	inputsarsim;
  int M = input->M;
  int N = input->N;
  int D = input->D;
  int Mext, Next;
  int offset;
  int k, l;
  int i, j;
  int cs, r;
  int x, y, dx, dy, x_dx, y_dy;
  float d, w;
  float span;
  float* sum_w;
  float* sum_w2;
  float* sum_wspan;
  float* sum_wspan2;
  float* diff;
  float cmean, cvar, alpha, alpha_new, clook;
  int percent;
  int s;
  float       			L;
  int				hWmin;
  int				hWmax;
  int				Wmax;
  int				hPmin;
  int				hPmax;
  int				hR;
  int				K;
  int				S;
  float				eta2;

  L = stats->L;
  hWmin = stats->hWmin;
  hWmax = stats->hWmax;
  Wmax = stats->Wmax;
  hPmin = stats->hPmin;
  hPmax = stats->hPmax;
  hR = stats->hR;
  K = stats->K;
  S = stats->S;
  eta2 = stats->eta2;

  { // Allocations
    inputsarsim = malloc(S * sizeof(sarsimdata*));
    binput = sardata_dup(input);
    for (s = 0; s < S; ++s)
      {
#pragma omp critical
	{
	  if (s)
	    binput = sargausscar(input, binput, s);
	}
	if (!(inputsarsim[s] = sarsim_glrwishart.create(L, binput)))
	  return NULL;
      }
    sardata_free(binput);
    if (!(sum_w      = calloc(M * N * S * K, sizeof(float))) ||
	!(sum_w2     = calloc(M * N * S * K, sizeof(float))) ||
	!(sum_wspan  = calloc(M * N * S * K * D, sizeof(float))) ||
	!(sum_wspan2 = calloc(M * N * S * K * D, sizeof(float))))
      {
	sarerror_perror();
	return NULL;
      }
    if (!(stack = malloc(S*K * sizeof(sardata*))))
      {
	sarerror_perror();
	return NULL;
      }
    for (k = 0; k < S*K; ++k)
      if (!(stack[k] = sardata_calloc_size(M, N, D)))
	{
	  sarerror_perror();
	  return NULL;
	}

    Mext = M+2*hPmax+1;
    Next = N+2*hPmax+1;
    diff = malloc(S * Mext * Next * sizeof(float));
  }
  {
    // Central pixel
    w = 1;
    for (k = 0; k < K; ++k)
      for (s = 0; s < S; ++s)
	for (x = 0; x < M; ++x)
	  for (y = 0; y < N; ++y)
	    {
	      for (i = 0; i < D; ++i)
		for (j = 0; j < D; ++j)
		  SARDATA_ACCESS(stack[s*K+k], x, y, i, j) =
		    w * SARDATA_ACCESS(input, x, y, i, j);
	      offset = OFFSET(s, k, x, y);
	      sum_w[offset] = w;
	      sum_w2[offset] = w * w;
	      for (i = 0; i < D; ++i)
		{
		  span = SARDATA_ACCESS(input, x, y, i, i);
		  sum_wspan[offset * D + i] = w * span;
		  sum_wspan2[offset * D + i] = w * span * span;
		}
	    }
    for (x = 0; x < M; ++x)
      for (y = 0; y < N; ++y)
	{
	  FLTDATA_ACCESS(outlook, x, y, 0) = 0;
	  FLTDATA_ACCESS(outhW, x, y, 0) = 1;
	  FLTDATA_ACCESS(outhP, x, y, 0) = hPmin;
	  FLTDATA_ACCESS(outS, x, y, 0) = 0;
	  for (i = 0; i < D; ++i)
	    for (j = 0; j < D; ++j)
	      SARDATA_ACCESS(output, x, y, i, j) =
		w * SARDATA_ACCESS(input, x, y, i, j);
	}

    // Other pixels
    l = 0;
    if (hR > 1)
      r = 1;
    else
      r = 0;
    for (cs = 1; cs <= hWmax; ++cs)
      {
	for (; l < stats->spirale_lengths[cs] && l < Wmax - 1; l=l+hR*hR+r)
	  {
	    r *= -1;
#pragma omp atomic
	    (*gl_cpt)++;
	    dx = stats->spirale_shifts[l+1][0];
	    dy = stats->spirale_shifts[l+1][1];
	    // Compute difference
	    for (s = 0; s < S; ++s)
	      {
		for (x = -hPmax-1; x < M+hPmax; ++x)
		  for (y = -hPmax-1; y < N+hPmax; ++y)
		    {
		      x_dx = MOD(x + dx, M);
		      y_dy = MOD(y + dy, N);
		      diff[DIFF_OFFSET(s) + (x+1+hPmax) * Next + (y+1+hPmax)] =
			sarsim_glrwishart.lsarsim(D, L,
						  SARSIMDATA_ACCESS(inputsarsim[s], MOD(x, M), MOD(y, N)),
						  SARSIMDATA_ACCESS(inputsarsim[s], x_dx, y_dy));
		    }
		// Compute commulative sums
		for (y = 1; y < Next; ++y)
		  diff[DIFF_OFFSET(s) + y] += diff[DIFF_OFFSET(s) + y-1];
		for (x = 1; x < Mext; ++x)
		  diff[DIFF_OFFSET(s) + x * Next] += diff[DIFF_OFFSET(s) + (x-1) * Next];
		for (x = 1; x < Mext; ++x)
		  for (y = 1; y < Next; ++y)
		    diff[DIFF_OFFSET(s) + x * Next + y] +=
		      + diff[DIFF_OFFSET(s) + (x-1) * Next + y]
		      + diff[DIFF_OFFSET(s) + x     * Next + (y-1)]
		      - diff[DIFF_OFFSET(s) + (x-1) * Next + (y-1)];

		// Perform K NL-means
		for (k = 0; k < K; ++k)
		  for (x = 0; x < M; ++x)
		    for (y = 0; y < N; ++y)
		      {
			// Candidate pixel
			x_dx = MOD(x + dx, M);
			y_dy = MOD(y + dy, N);

			// Extract weights for current patch size
			d =
			  + diff[DIFF_OFFSET(s) + (x+1+hPmax+k*hR+hPmin)   * Next + (y+1+hPmax+k*hR+hPmin)]
			  - diff[DIFF_OFFSET(s) + (x+1+hPmax+k*hR+hPmin)   * Next + (y+1+hPmax-k*hR-hPmin-1)]
			  - diff[DIFF_OFFSET(s) + (x+1+hPmax-k*hR-hPmin-1) * Next + (y+1+hPmax+k*hR+hPmin)]
			  + diff[DIFF_OFFSET(s) + (x+1+hPmax-k*hR-hPmin-1) * Next + (y+1+hPmax-k*hR-hPmin-1)];
			d /= (2*(k*hR+hPmin)+1) * (2*(k*hR+hPmin)+1);
			w = phi(d, SARSIMSTATS_ACCESS(stats, s, k, l));

			// Accumulation
			offset = OFFSET(s, k, x, y);
			for (i = 0; i < D; ++i)
			  for (j = 0; j < D; ++j)
			    SARDATA_ACCESS(stack[s*K+k], x, y, i, j) +=
			      w * SARDATA_ACCESS(input, x_dx, y_dy, i, j);
			sum_w[offset] += w;
			sum_w2[offset] += w * w;
			for (i = 0; i < D; ++i)
			  {
			    span = SARDATA_ACCESS(input, x_dx, y_dy, i, i);
			    sum_wspan[offset * D + i] += w * span;
			    sum_wspan2[offset * D + i] += w * span * span;
			  }
		      }
	      }
	    if (verbose)
#pragma omp critical
	      {
		percent = (100 * *gl_cpt * hR * hR / Wmax) / nb_windows;
		if (percent != (100 * (*gl_cpt-1) * hR * hR / Wmax) / nb_windows)
		  sarwaitbar_update(percent);
	      }
	  }
	// Aggregations
	if (cs >= hWmin)
	  for (s = 0; s < S; ++s)
	    for (k = 0; k < K; ++k)
	      for (x = 0; x < M; ++x)
		for (y = 0; y < N; ++y)
		  {
		    offset = OFFSET(s, k, x, y);
		    // Statistics
		    alpha = 0;
		    for (i = 0; i < D; ++i)
		      {
			cmean = sum_wspan[offset * D + i] / sum_w[offset];
			cvar = sum_wspan2[offset * D + i] / sum_w[offset] - cmean * cmean;

			alpha_new = fabsf(cvar - cmean * cmean * eta2);
			alpha_new = alpha_new / (alpha_new + cmean * cmean * eta2);

			if (alpha_new > alpha)
			  alpha = alpha_new;
		      }

		    // LLMMSE update
		    clook = 1. /
		      ((1 - alpha) * (1 - alpha) * (sum_w2[offset]-1) / (sum_w[offset] * sum_w[offset]) +
		       ((1 - alpha) / sum_w[offset] + alpha) * ((1 - alpha) / sum_w[offset] + alpha));
		    // Keep if equivalent number of look has increased
		    if (FLTDATA_ACCESS(outlook, x, y, 0) < clook)
		      {
			FLTDATA_ACCESS(outlook, x, y, 0) = clook;
			FLTDATA_ACCESS(outhW,   x, y, 0) = cs;
			FLTDATA_ACCESS(outhP,   x, y, 0) = k*hR+hPmin;
			FLTDATA_ACCESS(outS,    x, y, 0) = s;
			for (i = 0; i < D; ++i)
			  for (j = 0; j < D; ++j)
			    SARDATA_ACCESS(output, x, y, i, j) =
			      (1-alpha) * SARDATA_ACCESS(stack[s*K+k], x, y, i, j) / sum_w[offset] +
			      alpha * SARDATA_ACCESS(input, x, y, i, j);
		      }
		  }
      }
    free(diff);
  }
  for (k = 0; k < S*K; ++k)
    sardata_free(stack[k]);
  free(stack);
  free(sum_w);
  free(sum_w2);
  free(sum_wspan);
  free(sum_wspan2);
  for (s = 0; s < S; ++s)
    sarsim_glrwishart.free(inputsarsim[s]);
  free(inputsarsim);
  return output;
}

static sardata* suppress_zero(sardata* data)
{
  int i, j, k;
  double min = INFINITY;
  double minp = INFINITY;
  double value;
  for (i = 0; i < data->M; ++i)
    for (j = 0; j < data->N; ++j)
      for (k = 0; k < data->D; ++k)
	{
	  value = cabsf(SARDATA_ACCESS(data, i, j, k, k));
	  if (value < min)
	    min = value;
	  if (0 < value && value < minp)
	    minp = value;
	}
  if (min == 0.0)
    for (i = 0; i < data->M; ++i)
      for (j = 0; j < data->N; ++j)
	for (k = 0; k < data->D; ++k)
	  if (cabsf(SARDATA_ACCESS(data, i, j, k, k)) == min)
	    SARDATA_ACCESS(data, i, j, k, k) = minp;
  return data;
}

static sardata* nlsar(const sardata*		input,
		      sardata*			output,
		      const sarsimstats* const	stats,
		      int			verbose,
		      fltdata*       		outlook,
		      fltdata*       		outhW,
		      fltdata*       		outhP,
		      fltdata*       		outS)
{
  int M = input->M;
  int N = input->N;
  int D = input->D;
  int TN = M;
  int TM = N;
  int ext = stats->hPmax+stats->hWmax+3;
  int x, y;
  int w, h;
  int x_ext, y_ext;
  int w_ext, h_ext;
  int dx, dy;
  int k, l, m;
  int i, j;
  sardata* input_tmp;
  sardata* output_tmp = NULL;
  fltdata* outlook_tmp = NULL;
  fltdata* outhW_tmp = NULL;
  fltdata* outhP_tmp = NULL;
  fltdata* outS_tmp = NULL;
  int gl_cpt = 0;
  int alloc_outlook = outlook != NULL;
  int alloc_outhW   = outhW   != NULL;
  int alloc_outhP   = outhP   != NULL;
  int alloc_outS    = outS    != NULL;

  while (TM * TN * D > 1024*1024)
    {
      if (TM > TN)
	TM /= 2;
      else
	TN /= 2;
    }
#ifdef OMP
  int nb_procs;
  float s_nb_procs;
  nb_procs = omp_get_max_threads();
  s_nb_procs = floorf(sqrtf(nb_procs));
  TM = ceilf(MIN(TM, M) / s_nb_procs);
  TN = ceilf(MIN(TN, N) / (nb_procs / s_nb_procs));
#endif //!OMP
  TM = MAX(TM, 32);
  TN = MAX(TN, 32);

  if (verbose)
#ifdef OMP
    sarprintf("Computation (#proc=%d, #windows=%d)\n", nb_procs, ((M-1)/TM+1)*((N-1)/TN+1));
#else
  sarprintf("Computation (#proc=%d, #windows=%d)\n", 1, ((M-1)/TM+1)*((N-1)/TN+1));
#endif
  output  = sardata_realloc_size(output,  M, N, D);
  outlook = fltdata_realloc_size(outlook, M, N, 1);
  outhW   = fltdata_realloc_size(outhW,   M, N, 1);
  outhP   = fltdata_realloc_size(outhP,   M, N, 1);
  outS    = fltdata_realloc_size(outS,    M, N, 1);

  if (verbose)
    sarwaitbar_open();
#pragma omp parallel default(shared) private(k,l,m,x,y,w,h,x_ext,y_ext,w_ext,h_ext,dx,dy,i,j,input_tmp,output_tmp,outlook_tmp,outhW_tmp,outhP_tmp,outS_tmp)
  {
# pragma omp for schedule(dynamic) nowait
    for (m = 0; m < ((M-1)/TM+1) * ((N-1)/TN+1); ++m)
      {
	k = m / ((N-1)/TN+1);
	l = m % ((N-1)/TN+1);

	x = MAX(0, k * TM);
	y = MAX(0, l * TN);
	w = MIN(x + TM, M) - x;
	h = MIN(y + TN, N) - y;
	x_ext = MAX(0, x - ext);
	y_ext = MAX(0, y - ext);
	w_ext = MIN(x + w + ext, M) - x_ext;
	h_ext = MIN(y + h + ext, N) - y_ext;
	input_tmp  = sardata_calloc_size(TM + 2 * ext, TN + 2 * ext, D);
	input_tmp  = sardata_extract(input, input_tmp,
				     x_ext, y_ext,
				     w_ext, h_ext, 1);
	input_tmp   = suppress_zero(input_tmp);
	output_tmp  = sardata_calloc_size(TM + 2 * ext, TN + 2 * ext, D);
	outlook_tmp = fltdata_calloc_size(TM + 2 * ext, TN + 2 * ext, 1);
	outhW_tmp   = fltdata_calloc_size(TM + 2 * ext, TN + 2 * ext, 1);
	outhP_tmp   = fltdata_calloc_size(TM + 2 * ext, TN + 2 * ext, 1);
	outS_tmp    = fltdata_calloc_size(TM + 2 * ext, TN + 2 * ext, 1);
	output_tmp = nlsar_core(input_tmp, output_tmp,
				stats, verbose,
				outlook_tmp, outhW_tmp, outhP_tmp, outS_tmp,
				&gl_cpt, ((M-1)/TM+1)*((N-1)/TN+1));
	for (dx = 0; dx < w; ++dx)
	  for (dy = 0; dy < h; ++dy)
	    {
	      FLTDATA_ACCESS(outlook, x + dx, y + dy, 0) =
		FLTDATA_ACCESS(outlook_tmp, x - x_ext + dx, y - y_ext + dy, 0);
	      FLTDATA_ACCESS(outhW, x + dx, y + dy, 0) =
		FLTDATA_ACCESS(outhW_tmp, x - x_ext + dx, y - y_ext + dy, 0);
	      FLTDATA_ACCESS(outhP, x + dx, y + dy, 0) =
		FLTDATA_ACCESS(outhP_tmp, x - x_ext + dx, y - y_ext + dy, 0);
	      FLTDATA_ACCESS(outS, x + dx, y + dy, 0) =
		FLTDATA_ACCESS(outS_tmp, x - x_ext + dx, y - y_ext + dy, 0);
	      for (i = 0; i < D; ++i)
		for (j = 0; j < D; ++j)
		  SARDATA_ACCESS(output, x + dx, y + dy, i, j) =
		    SARDATA_ACCESS(output_tmp, x - x_ext + dx, y - y_ext + dy, i, j);
	    }
	sardata_free(input_tmp);
	sardata_free(output_tmp);
	fltdata_free(outlook_tmp);
	fltdata_free(outhW_tmp);
	fltdata_free(outhP_tmp);
	fltdata_free(outS_tmp);
      }
  }
  if (!alloc_outlook)
    fltdata_free(outlook);
  if (!alloc_outhW)
    fltdata_free(outhW);
  if (!alloc_outhP)
    fltdata_free(outhP);
  if (!alloc_outS)
    fltdata_free(outS);
  if (verbose)
    sarwaitbar_close();
  return output;
}

sardata* sarnlsar(const sardata*		input,
		  sardata*			output,
		  const sarsimstats* const	stats,
		  int				n_args,
		  ...)
{
  int verbose = 1;
  fltdata* outlook  = NULL;
  fltdata* outhW    = NULL;
  fltdata* outhP    = NULL;
  fltdata* outS     = NULL;
  int i;
  va_list ap;

  va_start(ap, n_args);
  for (i = 0; i < n_args; i++)
    switch (i)
      {
	case 0:
	  verbose = va_arg(ap, int);
	  break;
	case 1:
	  outlook = va_arg(ap, fltdata*);
	  break;
	case 2:
	  outhW = va_arg(ap, fltdata*);
	  break;
	case 3:
	  outhP = va_arg(ap, fltdata*);
	  break;
	case 4:
	  outS = va_arg(ap, fltdata*);
	  break;
	default:
	  sarerror_msg("Too many arguments");
	  return NULL;
      }
  va_end(ap);

  output = nlsar(input, output, stats,
		 verbose,
		 outlook, outhW, outhP, outS);
  if (!output)
    {
      sarerror_msg_msg("Cannot filter the image");
      return NULL;
    }

  return output;
}

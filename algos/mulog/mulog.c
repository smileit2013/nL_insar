/*
** mulog.c: implementation of the MuLoG filter as described in
**
**   Deledalle, C.A., Denis, L., Tabti, S. and Tupin, F., 2017.
**   MuLoG, or How to apply Gaussian denoisers to multi-channel SAR
**   speckle reduction?
**
**
** This file is part of NL-SAR Toolbox version 1.0.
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
** Started on  Wed Jul 24 15:46:54 2013 Charles-Alban Deledalle
** Last update Fri Jul 22 19:28:00 2016 Charles-Alban Deledalle
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdarg.h>
#include <math.h>
#include <complex.h>
#include <time.h>
#ifdef OMP
# include <omp.h>
#endif //!OMP
#ifdef GSL
# include <gsl/gsl_sf_psi.h>
#endif //!GSL
#include "tools/sarprintf.h"
#include "tools/sarwaitbar.h"
#include "data/sardata.h"
#include "data/fltdata.h"
#include "tools/sarerror.h"
#include "tools/mathtools.h"
#include "tools/matrixtools.h"

typedef fltdata* (*gauss_denoiser_func)(const fltdata*, fltdata*, float);

static int comp(const void* a, const void* b)
{
  if (*((float *) a) < *((float *) b))
    return -1;
  if (*((float *) a) > *((float *) b))
    return +1;
  return 0;
}

static float stdmad(const fltdata* x)
{
  int M = x->M;
  int N = x->N;
  int i, j, k;
  float* d;
  float md, res;

  d = malloc(M * (N-1) * sizeof(float));
  k = 0;
  for (i = 0; i < M; ++i)
    for (j = 0; j < N-1; ++j)
      {
	d[k] = FLTDATA_ACCESS(x, i, j, 0) - FLTDATA_ACCESS(x, i, j + 1, 0);
	++k;
      }
  qsort(d, M * (N - 1), sizeof(float), &comp);
  md = d[(M * (N-1)) / 2];
  k = 0;
  for (i = 0; i < M; ++i)
    for (j = 0; j < N-1; ++j)
      {
	d[k] = fabsf(d[k] - md);
	++k;
      }
  qsort(d, M * (N - 1), sizeof(float), &comp);
  res = d[(M * (N-1)) / 2] * 1.4826 / sqrtf(2);
  free(d);
  return res;
}

static fltdata* proxfishtipp(const fltdata*		x,
			     const fltdata*		y,
			     const fltdata*		yinit,
			     fltdata*			z,
			     float			lambda,
			     int			L)
{
  int M = x->M;
  int N = x->N;
  float vx, vy, vyinit, vz;
  int i, j, k;

  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      {
	vx = FLTDATA_ACCESS(x, i, j, 0);
	vy = FLTDATA_ACCESS(y, i, j, 0);
	vyinit = FLTDATA_ACCESS(yinit, i, j, 0);
	vz = (vx + vyinit / lambda) / (1. + 1. / lambda);
	for (k = 0; k < 10; ++k)
	  {
	    vz = vz -
	      (vz - vx + lambda * L * (1 - expf(vy - vz))) /
	      (1 + lambda * L * expf(vy - vz));
	  }
	FLTDATA_ACCESS(z, i, j, 0) = vz;
      }
  return z;
}

static fltdata* admm(const fltdata*		y,
		     const fltdata*		yinit,
		     fltdata*			x,
		     float			sig,
		     int			L,
		     const gauss_denoiser_func 	denoiser,
		     int			verbose,
		     int*			gl_cpt,
		     int			nb_windows,
		     void*			hwaitbar)
{
  int M = y->M;
  int N = y->N;
  fltdata* z, * e;
  fltdata* xold, * zold, * eold;
  float beta;
  float lambda = 1;
  float eta, gamma;
  float d, dold, dtmp;
  const int T = 6;
  int i, j, k;
  float percent;

  beta = lambda / (sig * sig);
  eta  = .95;
  gamma = 1.05;

  e = fltdata_alloc_size(M, N, 1);
  x = fltdata_copy(yinit, x);
  z = fltdata_calloc_size(M, N, 1);
  if (!(z = denoiser(x, z, sig)))
    {
      sarerror_msg_msg("An error occurs");
      return NULL;
    }
  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      {
	FLTDATA_ACCESS(e, i, j, 0) =
	  FLTDATA_ACCESS(z, i, j, 0) - 	FLTDATA_ACCESS(x, i, j, 0);
	FLTDATA_ACCESS(x, i, j, 0) =
	  FLTDATA_ACCESS(z, i, j, 0) + 	FLTDATA_ACCESS(e, i, j, 0);
      }
  d = 0;
  xold = fltdata_dup(x);
  zold = fltdata_dup(z);
  eold = fltdata_dup(e);
  dold = INFINITY;
  for (k = 0; k < T; ++k)
    {
#pragma omp atomic
      (*gl_cpt)++;
      for (i = 0; i < M; ++i)
	for (j = 0; j < N; ++j)
	  FLTDATA_ACCESS(z, i, j, 0) =
	    FLTDATA_ACCESS(z, i, j, 0) + FLTDATA_ACCESS(e, i, j, 0);
      x = proxfishtipp(z, y, yinit, x, 1. / beta, L);
      if (k == T - 1)
	break;
      for (i = 0; i < M; ++i)
	for (j = 0; j < N; ++j)
	  FLTDATA_ACCESS(e, i, j, 0) =
	    FLTDATA_ACCESS(x, i, j, 0) - FLTDATA_ACCESS(e, i, j, 0);
      if (!(z = denoiser(e, z, sqrt(lambda / beta))))
	{
	  sarerror_msg_msg("An error occurs");
	  return NULL;
	}
      for (i = 0; i < M; ++i)
	for (j = 0; j < N; ++j)
	  FLTDATA_ACCESS(e, i, j, 0) =
	    FLTDATA_ACCESS(z, i, j, 0) - FLTDATA_ACCESS(e, i, j, 0);

      dtmp = 0;
      for (i = 0; i < M; ++i)
	for (j = 0; j < N; ++j)
	  dtmp = dtmp +
	    (FLTDATA_ACCESS(x, i, j, 0) - FLTDATA_ACCESS(xold, i, j, 0)) *
	    (FLTDATA_ACCESS(x, i, j, 0) - FLTDATA_ACCESS(xold, i, j, 0));
      d = sqrt(dtmp);
      dtmp = 0;
      for (i = 0; i < M; ++i)
	for (j = 0; j < N; ++j)
	  dtmp = dtmp +
	    (FLTDATA_ACCESS(z, i, j, 0) - FLTDATA_ACCESS(zold, i, j, 0)) *
	    (FLTDATA_ACCESS(z, i, j, 0) - FLTDATA_ACCESS(zold, i, j, 0));
      d += dtmp;
      dtmp = 0;
      for (i = 0; i < M; ++i)
	for (j = 0; j < N; ++j)
	  dtmp = dtmp +
	    (FLTDATA_ACCESS(e, i, j, 0) - FLTDATA_ACCESS(eold, i, j, 0)) *
	    (FLTDATA_ACCESS(e, i, j, 0) - FLTDATA_ACCESS(eold, i, j, 0));
      d += dtmp;
      if (d > eta * dold)
	beta = gamma * beta;
      xold = fltdata_copy(x, xold);
      zold = fltdata_copy(z, zold);
      eold = fltdata_copy(e, eold);
      dold = d;
      if (verbose)
#pragma omp critical
	{
	  percent = (100 * *gl_cpt / (T-1)) / nb_windows;
	  if (percent != (100 * (*gl_cpt-1) / (T-1)) / nb_windows)
	    sarwaitbar_update(hwaitbar, percent);
	}
    }
  fltdata_free(xold);
  fltdata_free(zold);
  fltdata_free(eold);
  fltdata_free(z);
  fltdata_free(e);
  return x;
}

static sardata* mulog_core(const sardata*		C,
			   sardata*			Sigma,
			   int				L,
			   const gauss_denoiser_func	denoiser,
			   int				verbose,
			   int*				gl_cpt,
			   int				nb_windows,
			   void*			hwaitbar)
{
#ifndef GSL
  sarerror_msg("MuLoG requires the GSL to be installed.\n"
	       "Please install the GSL, reconfigure and recompile.");
  return NULL;
#else //!GSL
  fltdata* y;
  fltdata* yinit;
  fltdata* x;
  int i, j;
  int M = C->M;
  int N = C->N;
  float sig;

  // Take the log of the input
  y = fltdata_alloc_size(M, N, 1);
  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      FLTDATA_ACCESS(y, i, j, 0) = logf(SARDATA_ACCESS(C, i, j, 0, 0));
  // Initialization is debiased in intensity
  //   - only the initialization (helps to converge faster)
  //   - the original C will be given for the data fidelity term
  //   - used as initiatlisation of ADMM and Newton
  yinit = fltdata_alloc_size(M, N, 1);
  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      FLTDATA_ACCESS(yinit, i, j, 0) =
	FLTDATA_ACCESS(y, i, j, 0) + logf(L) - gsl_sf_psi(L);
  // Estimate the standard deviation of (log)speckle
  sig = stdmad(y);
  // Run ADMM
  x = fltdata_dup(yinit);
  if (!(x = admm(y, yinit, x, sig, L, denoiser,
		 verbose, gl_cpt, nb_windows, hwaitbar)))
    return NULL;
  // Take the exp of the result
  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      FLTDATA_ACCESS(Sigma, i, j, 0) = expf(SARDATA_ACCESS(x, i, j, 0, 0));
  // Clear memory and return
  fltdata_free(x);
  fltdata_free(yinit);
  fltdata_free(y);
  return Sigma;
#endif //!GSL
}

static sardata* suppress_zero(sardata* data)
{
  int i, j, k, l;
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
	    {
	      for (l = 0; l < data->D; ++l)
		{
		  SARDATA_ACCESS(data, i, j, k, l) = 0;
		  SARDATA_ACCESS(data, i, j, l, k) = 0;
		}
	      SARDATA_ACCESS(data, i, j, k, k) = minp;
	    }
  return data;
}


static sardata* mulog(const sardata*			input,
		      sardata*				output,
		      int				L,
		      const gauss_denoiser_func		denoiser,
		      int				verbose)
{
  sardata* input_tmp;
  int M = input->M;
  int N = input->N;
  int D = input->D;
  int gl_cpt = 0;
  void* hwaitbar = NULL;

  if (input->D != 1)
    {
      sarerror_msg("MuLoG for multidimensional array not implemented yet.\n"
		   "Please use the MATLAB version available online.");
      return NULL;
    }
  output   = sardata_realloc_size(output, M, N, D);
  if (verbose)
    hwaitbar = sarwaitbar_open();
  if (verbose)
    sarwaitbar_update(hwaitbar, 0);
  input_tmp  = sardata_dup(input);
  input_tmp  = suppress_zero(input_tmp);
  output = mulog_core(input_tmp, output, L, denoiser,
		      verbose, &gl_cpt, 1, hwaitbar);
  sardata_free(input_tmp);
  if (verbose)
    sarwaitbar_close(hwaitbar);
  return output;
}

/* static fltdata* dummy(const fltdata* y, */
/* 		      fltdata* x, */
/* 		      float sig) */
/* { */
/*   int M = y->M; */
/*   int N = y->N; */
/*   int i, j; */
/*   int k, l; */
/*   int P = 1; */

/*   x = fltdata_realloc_size(x, M, N, 1); */
/*   for (i = 0; i < M; ++i) */
/*     for (j = 0; j < N; ++j) */
/*       for (k = -P; k <= +P; ++k) */
/* 	for (l = -P; l <= +P; ++l) */
/* 	  FLTDATA_ACCESS(x, i, j, 0) += */
/* 	    FLTDATA_ACCESS(y, */
/* 			   MIN(MAX(i+k, 0), M-1), */
/* 			   MIN(MAX(j+l, 0), N-1), 0) */
/* 	    / (2 * P + 1) / (2 * P + 1); */
/*   return x; */
/* } */

fltdata* bm3d(const fltdata* y, fltdata* x, float sig);

sardata* sarmulog(const sardata*		input,
		  sardata*			output,
		  int				L)
{
  gauss_denoiser_func	denoiser = NULL;
  int verbose = 1;

  sarprintf("Warning: This version of MuLoG is under development.\n"
	    "Please use instead the MATLAB version available online.\n");

  sarprintf("Using (IPOL)BM3D as Gaussian denoiser.\n");

  denoiser = &bm3d;
  output = mulog(input, output, L, denoiser, verbose);
  if (!output)
    {
      sarerror_msg_msg("Cannot filter the image");
      return NULL;
    }

  return output;
}

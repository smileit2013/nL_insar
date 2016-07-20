/*
** fltboxcar.c: implementation of the boxcar filter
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
** Started on  Wed Jul 24 14:58:54 2013 Charles-Alban Deledalle
** Last update Wed Nov 20 18:05:05 2013 Charles-Alban Deledalle
*/

#include <stdlib.h>
#include <complex.h>
#ifdef FFTW3F
# include <fftw3.h>
#endif
#include "data/fltdata.h"
#include "tools/mathtools.h"
#include "carfilter.h"


#ifndef FFTW3F

fltdata* fltboxcar(const fltdata* input, fltdata* output, int hWx, int hWy)
{
  int M = input->M;
  int N = input->N;
  int D = input->D;
  int di, dj, i_di, j_dj;
  int i, j, k;
  float norm, w;


  output = fltdata_realloc_size(output, M, N, D);
  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      for (k = 0; k < D; ++k)
	FLTDATA_ACCESS(output, i, j, k) = 0;
  norm = 0;
  for (di = -hWx; di <= hWx; ++di)
    for (dj = -hWy; dj <= hWy; ++dj)
      norm += 1;
  for (di = -hWx; di <= hWx; ++di)
    for (dj = -hWy; dj <= hWy; ++dj)
	{
	  w = 1. / norm;
	  for (i = 0; i < M; ++i)
	    for (j = 0; j < N; ++j)
	      {
		i_di = MOD(i + di, M);
		j_dj = MOD(j + dj, N);
		for (k = 0; k < D; ++k)
		  FLTDATA_ACCESS(output, i, j, k) +=
		    w * FLTDATA_ACCESS(input, i_di, j_dj, k);
	      }
	}
  return output;
}

fltdata* fltdiskcar(const fltdata* input, fltdata* output, int hW)
{
  int M = input->M;
  int N = input->N;
  int D = input->D;
  int di, dj, i_di, j_dj;
  int i, j, k;
  float norm, w;


  output = fltdata_realloc_size(output, M, N, D);
  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      for (k = 0; k < D; ++k)
	FLTDATA_ACCESS(output, i, j, k) = 0;
  norm = 0;
  for (di = -hW; di <= hW; ++di)
    for (dj = -hW; dj <= hW; ++dj)
      if (di * di + dj * dj <= (hW+0.5) * (hW+0.5))
	norm += 1;
  for (di = -hW; di <= hW; ++di)
    for (dj = -hW; dj <= hW; ++dj)
      if (di * di + dj * dj <= (hW+0.5) * (hW+0.5))
	{
	  w = 1. / norm;
	  for (i = 0; i < M; ++i)
	    for (j = 0; j < N; ++j)
	      {
		i_di = MOD(i + di, M);
		j_dj = MOD(j + dj, N);
		for (k = 0; k < D; ++k)
		  FLTDATA_ACCESS(output, i, j, k) +=
		    w * FLTDATA_ACCESS(input, i_di, j_dj, k);
	      }
	}
  return output;
}

#else

fltdata* fltboxcar(const fltdata* input, fltdata* output, int hWx, int hWy)
{
  int M = input->M;
  int N = input->N;
  int D = input->D;
  int di, dj, t, i_di, j_dj;
  int norm;
  float complex* tmparray;

  fftwf_plan plan;

  int sizes[3];
  sizes[0] = M;
  sizes[1] = N;
  sizes[2] = D;

  if (input == output)
    output = fltdata_alloc_size(M, N, D);
  else
    output = fltdata_realloc_size(output, M, N, D);

  tmparray = malloc(M * N * D * sizeof(float complex));
  int i, j, k;
  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      for (k = 0; k < D; ++k)
	tmparray[(i * N + j) * D + k] = FLTDATA_ACCESS(input, i, j, k);

  fftwf_complex* kernel = fftwf_malloc(M * N * D * sizeof(fftwf_complex));
  for (t = 0; t < M * N * D; ++t)
    kernel[t] = 0;
  norm = 0;
  for (di = -hWx; di <= hWx; ++di)
    for (dj = -hWy; dj <= hWy; ++dj)
      {
	i_di = MOD(di, M);
	j_dj = MOD(dj, N);
	kernel[(i_di * N + j_dj) * D] = 1;
	norm++;
      }
  plan = fftwf_plan_dft(3, sizes,
			kernel, kernel,
			FFTW_FORWARD, FFTW_ESTIMATE);
  fftwf_execute(plan);
  fftwf_destroy_plan(plan);

  plan = fftwf_plan_dft(3, sizes,
			tmparray, tmparray,
			FFTW_FORWARD, FFTW_ESTIMATE);
  fftwf_execute(plan);
  fftwf_destroy_plan(plan);

  for (t = 0; t < M * N * D; ++t)
    tmparray[t] *= conj(kernel[t]) / (M * N * D) / norm;

  plan = fftwf_plan_dft(3, sizes,
			tmparray, tmparray,
			FFTW_BACKWARD, FFTW_ESTIMATE);
  fftwf_execute(plan);
  fftwf_destroy_plan(plan);
  fftwf_free(kernel);
  fftwf_cleanup();

  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      for (k = 0; k < D; ++k)
	FLTDATA_ACCESS(output, i, j, k) =
	  crealf(tmparray[(i * N + j) * D + k]);
  free(tmparray);

  return output;
}

fltdata* fltdiskcar(const fltdata* input, fltdata* output, int hW)
{
  int M = input->M;
  int N = input->N;
  int D = input->D;
  int di, dj, t, i_di, j_dj;
  int norm;
  float complex* tmparray;

  fftwf_plan plan;

  int sizes[3];
  sizes[0] = M;
  sizes[1] = N;
  sizes[2] = D;

  if (input == output)
    output = fltdata_alloc_size(M, N, D);
  else
    output = fltdata_realloc_size(output, M, N, D);

  tmparray = malloc(M * N * D * sizeof(float complex));
  int i, j, k;
  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      for (k = 0; k < D; ++k)
	tmparray[(i * N + j) * D + k] = FLTDATA_ACCESS(input, i, j, k);

  fftwf_complex* kernel = fftwf_malloc(M * N * D * sizeof(fftwf_complex));
  for (t = 0; t < M * N * D; ++t)
    kernel[t] = 0;
  norm = 0;
  for (di = -hW; di <= hW; ++di)
    for (dj = -hW; dj <= hW; ++dj)
      if (di * di + dj * dj <= (hW+0.5) * (hW+0.5))
	{
	  i_di = MOD(di, M);
	  j_dj = MOD(dj, N);
	  kernel[(i_di * N + j_dj) * D] = 1;
	  norm++;
	}
  plan = fftwf_plan_dft(3, sizes,
			kernel, kernel,
			FFTW_FORWARD, FFTW_ESTIMATE);
  fftwf_execute(plan);
  fftwf_destroy_plan(plan);

  plan = fftwf_plan_dft(3, sizes,
			tmparray, tmparray,
			FFTW_FORWARD, FFTW_ESTIMATE);
  fftwf_execute(plan);
  fftwf_destroy_plan(plan);

  for (t = 0; t < M * N * D; ++t)
    tmparray[t] *= conj(kernel[t]) / (M * N * D) / norm;

  plan = fftwf_plan_dft(3, sizes,
			tmparray, tmparray,
			FFTW_BACKWARD, FFTW_ESTIMATE);
  fftwf_execute(plan);
  fftwf_destroy_plan(plan);
  fftwf_free(kernel);
  fftwf_cleanup();

  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      for (k = 0; k < D; ++k)
	FLTDATA_ACCESS(output, i, j, k) =
	  crealf(tmparray[(i * N + j) * D + k]);
  free(tmparray);

  return output;
}

#endif

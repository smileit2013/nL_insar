/*
** sarnlsar.c: Matlab interface for the precomputation NL-SAR filter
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
** Started on  Wed Jul 24 16:02:09 2013 Charles-Alban Deledalle
** Last update Fri Jul 22 19:11:31 2016 Charles-Alban Deledalle
*/

#ifdef __MINGW32__
typedef unsigned short char16_t;
#endif

#include <mex.h>
#include <string.h>
#include "data/sardata.h"
#include "data/fltdata.h"
#include "tools/sarerror.h"
#include "algos/nlsar/sarsimstats.h"

static void usage()
{
  char str[1024];
  sprintf(str, "usage: stats = sarnlstats(sarin, L, [verbose, "
	  "hWmin=1, hWmax=12, hPmin=0, hPmax=5, simfunc='glr'])\n");
  mexErrMsgTxt(str);
}

#define isScalarValue(a) (mxIsNumeric(a) && !mxIsComplex(a) && mxGetM(a) == 1 && mxGetN(a) == 1)
#define isString(a) (mxIsChar(a) && mxGetM(a) == 1)

typedef union {
    double	d;
    void*	p;
} double_and_ptr ;

void mexFunction(int nlhs, mxArray *plhs[],
		 int nrhs, const mxArray *prhs[])
{
  float L = 1;
  int verbose = 1, hWmin=1, hWmax = 12, hPmin=0, hPmax = 5;
  char* simfunc = strdup("glr");
  int M, N, D;
  sardata* input;
  sarsimstats* stats;
  const mwSize* sizes;
  int i, j, k, l;

  if (nrhs < 2 || nrhs > 8 || nlhs > 1)
    {
      usage();
      return;
    }
  if (mxIsSingle(prhs[0]) != 1 || mxGetNumberOfDimensions(prhs[0]) != 4)
    {
      mexErrMsgTxt("First argument should be in single precision and have 4 dimensions.\n");
      return;
    }
  if (!isScalarValue(prhs[1]) ||
      (nrhs > 2 && !isScalarValue(prhs[2])) ||
      (nrhs > 3 && !isScalarValue(prhs[3])) ||
      (nrhs > 4 && !isScalarValue(prhs[4])) ||
      (nrhs > 5 && !isScalarValue(prhs[5])) ||
      (nrhs > 6 && !isScalarValue(prhs[6])) ||
      (nrhs > 7 && (mxIsChar(prhs[7]) != 1 || mxGetM(prhs[7]) != 1)))
    {
      usage();
      return;
    }
  L = (float) *mxGetPr(prhs[1]);
  if (nrhs > 2) verbose = (int) *mxGetPr(prhs[2]);
  if (nrhs > 3) hWmin = (int) *mxGetPr(prhs[3]);
  if (nrhs > 4) hWmax = (int) *mxGetPr(prhs[4]);
  if (nrhs > 5) hPmin = (int) *mxGetPr(prhs[5]);
  if (nrhs > 6) hPmax = (int) *mxGetPr(prhs[6]);
  if (nrhs > 7)
    {
      int sim_len = mxGetM(prhs[7]) * mxGetN(prhs[7]) + 1;
      simfunc = realloc(simfunc, sim_len * sizeof(char));
      mxGetString(prhs[7], simfunc, sim_len);
      printf("here %s %d\n", simfunc, sim_len);
    }

  // Load input image
  sizes = mxGetDimensions(prhs[0]);
  if (sizes[0] != sizes[1])
    {
      mexErrMsgTxt("First argument should have equal first two dimensions (covariance matrix).\n");
      return;
    }
  M = sizes[3];
  N = sizes[2];
  D = sizes[1];
  if (!(input = sardata_alloc_size(M, N, D)))
    {
      sarerror_msg_msg("Cannot allocate memory");
      mexErrMsgTxt(sarerror);
      return;
    }
#if mxGetImagData == mxGetImagDataIsDeprecated
  if (mxIsComplex(prhs[0]))
    {
      float complex* Pri = (float complex*) mxGetComplexSingles(prhs[0]);
      for (i = 0; i < M; ++i)
	for (j = 0; j < N; ++j)
	  for (k = 0; k < D; ++k)
	    for (l = 0; l < D; ++l)
	      SARDATA_ACCESS(input, i, j, k, l) =
		Pri[(((i * N) + j) * D + k) * D + l];
    }
  else
    {
      float* Pri = (float*) mxGetSingles(prhs[0]);
      for (i = 0; i < M; ++i)
	for (j = 0; j < N; ++j)
	  for (k = 0; k < D; ++k)
	    for (l = 0; l < D; ++l)
	      SARDATA_ACCESS(input, i, j, k, l) =
		Pri[(((i * N) + j) * D + k) * D + l];
    }
#else
  float* Pr = mxGetData(prhs[0]);
  float* Pi = mxGetImagData(prhs[0]);
  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      for (k = 0; k < D; ++k)
	for (l = 0; l < D; ++l)
	  if (mxIsComplex(prhs[0]))
	    SARDATA_ACCESS(input, i, j, k, l) =
	      Pr[(((i * N) + j) * D + k) * D + l]
	      + I * Pi[(((i * N) + j) * D + k) * D + l];
	  else
	    SARDATA_ACCESS(input, i, j, k, l) =
	      Pr[(((i * N) + j) * D + k) * D + l];
#endif

  if (!(stats = sarnlstats(input, L, 6, verbose,
			   hWmin, hWmax, hPmin, hPmax,
			   simfunc)))
    {
      mexErrMsgTxt(sarerror);
      return;
    }
  sardata_free(input);
  free(simfunc);

  mwSize sizes_out = 1;
  plhs[0] = mxCreateNumericArray(1, &sizes_out, mxDOUBLE_CLASS, mxREAL);
  double* p = mxGetData(plhs[0]);
  double_and_ptr s;
  s.p = stats;
  *p = s.d;
}

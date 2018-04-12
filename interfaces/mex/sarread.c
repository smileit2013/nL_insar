/*
** sarread.c: Matlab interface to load SAR data from disk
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
** Last update Tue Jul 19 18:21:57 2016 Charles-Alban Deledalle
*/

#ifdef __MINGW32__
typedef unsigned short char16_t;
#endif

#include <mex.h>
#include <stdio.h>
#include <string.h>
#include "tools/sarerror.h"
#include "data/sardata.h"
#include "data/iosar.h"

static void usage()
{
  char str[1024];
  sprintf(str, "usage: sarout = sarread(filename, [xoffset, yoffset, width, height])\n");
  mexErrMsgTxt(str);
}

#define isScalarValue(a) (mxIsNumeric(a) && !mxIsComplex(a) && mxGetM(a) == 1 && mxGetN(a) == 1)

void mexFunction(int nlhs, mxArray *plhs[],
		 int nrhs, const mxArray *prhs[])
{
  long int xoffset = 0;
  long int yoffset = 0;
  long int width   = -1;
  long int height  = -1;

  if (nrhs < 1 || nrhs > 5 || nlhs > 1)
    {
      usage();
      return;
    }
  if ((mxIsChar(prhs[0]) != 1 || mxGetM(prhs[0]) != 1) ||
      (nrhs > 1 && !isScalarValue(prhs[1])) ||
      (nrhs > 2 && !isScalarValue(prhs[2])) ||
      (nrhs > 3 && !isScalarValue(prhs[3])) ||
      (nrhs > 4 && !isScalarValue(prhs[4])))

    {
      usage();
      return;
    }

  int fn_in_len = mxGetM(prhs[0]) * mxGetN(prhs[0]) + 1;
  char* fn_in  = mxCalloc(fn_in_len, sizeof(char));
  mxGetString(prhs[0], fn_in, fn_in_len);

  if (nrhs > 1) xoffset = (long int) *mxGetPr(prhs[1]);
  if (nrhs > 2) yoffset = (long int) *mxGetPr(prhs[2]);
  if (nrhs > 3) width   = (long int) *mxGetPr(prhs[3]);
  if (nrhs > 4) height  = (long int) *mxGetPr(prhs[4]);

  int i, j, k, l, M, N, D;
  sardata* sar_out = sardata_alloc();
  if (!(sar_out = sarread_header(fn_in, sar_out)))
    {
      mexErrMsgTxt(sarerror);
      return;
    }
  if (!(sar_out = sarread_extract(fn_in, sar_out, xoffset, yoffset, width, height)))
    {
      mexErrMsgTxt(sarerror);
      return;
    }

  if (nlhs >= 1)
    {
      mwSize sizes[4];
      M = sar_out->M;
      N = sar_out->N;
      D = sar_out->D;
      sizes[0] = D;
      sizes[1] = D;
      sizes[2] = N;
      sizes[3] = M;
      plhs[0] = mxCreateNumericArray(4, sizes, mxSINGLE_CLASS, mxCOMPLEX);
#if mxGetImagData == mxGetImagDataIsDeprecated
      float complex* Pri = (float complex*) mxGetComplexSingles(plhs[0]);
      for (i = 0; i < M; ++i)
	for (j = 0; j < N; ++j)
	  for (k = 0; k < D; ++k)
	    for (l = 0; l < D; ++l)
	      {
		Pri[(((i * N) + j) * D + k) * D + l] = SARDATA_ACCESS(sar_out, i, j, k, l);
	      }
#else
      float* Pr = mxGetData(plhs[0]);
      float* Pi = mxGetImagData(plhs[0]);
      for (i = 0; i < M; ++i)
        for (j = 0; j < N; ++j)
          for (k = 0; k < D; ++k)
            for (l = 0; l < D; ++l)
              {
		Pr[(((i * N) + j) * D + k) * D + l] = crealf(SARDATA_ACCESS(sar_out, i, j, k, l));
		Pi[(((i * N) + j) * D + k) * D + l] = cimagf(SARDATA_ACCESS(sar_out, i, j, k, l));
	      }
#endif
    }
  sardata_free(sar_out);
}

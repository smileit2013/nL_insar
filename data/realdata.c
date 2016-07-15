/*
*   realdata.c: functions declarations for manipulation of SAR data.
*
*   This file is part of NL-SAR version 0.1.
*
*   Copyright Charles Deledalle (2011)
*   contributor(s): Charles Deledalle
*
*   charles (dot) deledalle (at) gmail (dot) com
*
*   This software is a computer program whose purpose is to provide a
*   suite of tools to manipulate SAR images.
*
*   This software is governed by the CeCILL license under French law and
*   abiding by the rules of distribution of free software. You can use,
*   modify and/ or redistribute the software under the terms of the CeCILL
*   license as circulated by CEA, CNRS and INRIA at the following URL
*   "http://www.cecill.info".
*
*   As a counterpart to the access to the source code and rights to copy,
*   modify and redistribute granted by the license, users are provided only
*   with a limited warranty and the software's author, the holder of the
*   economic rights, and the successive licensors have only limited
*   liability.
*
*   In this respect, the user's attention is drawn to the risks associated
*   with loading, using, modifying and/or developing or reproducing the
*   software by the user in light of its specific status of free software,
*   that may mean that it is complicated to manipulate, and that also
*   therefore means that it is reserved for developers and experienced
*   professionals having in-depth computer knowledge. Users are therefore
*   encouraged to load and test the software's suitability as regards their
*   requirements in conditions enabling the security of their systems and/or
*   data to be ensured and, more generally, to use and operate it in the
*   same conditions as regards security.
*
*   The fact that you are presently reading this means that you have had
*   knowledge of the CeCILL license and that you accept its terms.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "tools/sarerror.h"
#include "tools/matrixtools.h"
#include "sardata.h"

sardata* sardata_alloc()
{
  sardata* new = malloc(sizeof(sardata));
  new->M = 0;
  new->N = 0;
  new->D = 0;
  new->array = NULL;
  return new;
}

sardata* sardata_alloc_size(int M, int N, int D)
{
  sardata* new = malloc(sizeof(sardata));
  new->M = M;
  new->N = N;
  new->D = D;
  new->array = malloc(M * N * D * D * sizeof(float complex));
  return new;
}

sardata* sardata_calloc_size(int M, int N, int D)
{
  sardata* new = malloc(sizeof(sardata));
  new->M = M;
  new->N = N;
  new->D = D;
  new->array = calloc(M * N * D * D, sizeof(float complex));
  return new;
}

sardata* sardata_realloc_size(sardata* sar, int M, int N, int D)
{
  int i, j;
  if (!sar)
    return sardata_alloc_size(M, N, D);
  if (sar->N == N)
    {
      sar->M = M;
      return sar;
    }
  if (M * N > sar->M * sar->N)
    sar->array = realloc(sar->array, D * D * M * N * sizeof(unsigned char));
  if (N > sar->N)
    for (i = MIN(M, sar->M) - 1; i >= 0; --i)
      for (j = MIN(N, sar->N) - 1; j >= 0; --j)
	memcpy(&sar->array[(i * N + j) * D * D],
	       &SARDATA_ACCESS(sar, i, j, 0, 0),
	       D * D * sizeof(unsigned char));
  else
    for (i = 0; i < MIN(M, sar->M); ++i)
      for (j = 0; j < MIN(N, sar->N); ++j)
	memcpy(&sar->array[(i * N + j) * D * D],
	       &SARDATA_ACCESS(sar, i, j, 0, 0),
	       D * D * sizeof(unsigned char));
  if (M * N <= sar->M * sar->N)
    sar->array = realloc(sar->array, D * D * M * N * sizeof(unsigned char));
  sar->M = M;
  sar->N = N;
  return sar;
}

sardata* sardata_free(sardata* old)
{
  if (old)
    {
      if (old->array)
	free(old->array);
      free(old);
    }
  return NULL;
}

sardata* sardata_copy(const sardata* src, sardata* dst)
{
  if (dst->M != src->M || dst->N != src->N || dst->D != src->D)
    {
      dst->M = src->M;
      dst->N = src->N;
      dst->D = src->D;
      dst->array = realloc(dst->array,
			   dst->M * dst->N * dst->D * dst->D * sizeof(float complex));
    }
  memcpy(dst->array, src->array, dst->M * dst->N * dst->D * dst->D * sizeof(float complex));
  return dst;
}

sardata* sardata_extract(const sardata* src, sardata* dst,
			 long int xoffset, long int yoffset,
			 long int width, long int height,
			 long int step)
{
  long int i, j;

  if (xoffset < 0 ||
      yoffset < 0 ||
      xoffset + width > src->M ||
      yoffset + height > src->N)
    {
      sarerror_msg("Limits out of bounds");
      return NULL;
    }
  dst->M = width / step;
  dst->N = height / step;
  dst->D = src->D;
  if (!(dst->array = realloc(dst->array,
			     dst->M * dst->N * dst->D * dst->D * sizeof(float complex))))
    {
      sarerror_perror();
      return NULL;
    }
  if (step <= 1)
    for (i = 0; i < width; ++i)
      {
	memcpy(&SARDATA_ACCESS(dst, i, 0, 0, 0),
	       &SARDATA_ACCESS(src, xoffset + i, yoffset, 0, 0),
	       1 * dst->N * dst->D * dst->D * sizeof(float complex));
      }
  else
    for (i = 0; i < width && i / step < dst->M; i += step)
      for (j = 0; j < height && j / step < dst->N; j += step)
	memcpy(&SARDATA_ACCESS(dst, i / step, j / step, 0, 0),
	       &SARDATA_ACCESS(src, xoffset + i, yoffset + j, 0, 0),
	       1 * dst->D * dst->D * sizeof(float complex));
  return dst;
}

sardata* sardata_dup(const sardata* src)
{
  sardata* new = sardata_alloc();
  return sardata_copy(src, new);
}

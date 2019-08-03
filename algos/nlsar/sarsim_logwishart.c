/*
** sarsim_geowishart.c: Geo between data following a Wishart distribution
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
** Started on  Wed Jul 24 15:46:27 2013 Charles-Alban Deledalle
** Last update Fri Jul 22 17:30:50 2016 Charles-Alban Deledalle
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include "tools/sarerror.h"
#include "tools/sarprintf.h"
#include "tools/mathtools.h"
#include "tools/matrixtools.h"
#include "sarsim.h"
#include "sardiagload.h"

#define DATA_WISHART_Log(data, k, l)		(((float complex*) (data))[(k) * D + (l)])

#define LOGDATA_WISHART_Log(stats, i, j)	((float complex*) (SARSIMDATA_ACCESS((stats), (i), (j))))

sarsimdata* logdata_wishart_create(float L, const sardata* sar)
{
  int M = sar->M;
  int N = sar->N;
  int D = sar->D;
  int i, j, k, l, m;
  sardata* sar_norm = NULL;
  float norm = 0;

#if defined(BLAS) && defined(LAPACK)
  long int info, longD = D, ldv;
  float complex work[6];
  long int lwork = 6;
  float complex E_C[12];
  float complex V_C[12];
  float rwork[24];
#endif

  sar_norm = sardiagload(sar, sar_norm, L);
  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      for (k = 0; k < D; ++k)
	norm += SARDATA_ACCESS(sar_norm, i, j, k, k);
  norm /= M * N;
  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      for (k = 0; k < D; ++k)
	for (l = 0; l < D; ++l)
	  SARDATA_ACCESS(sar_norm, i, j, k, l) /= norm;

  sarsimdata* res = malloc(sizeof(sarsimdata));
  if (!res)
    {
      sarerror_perror();
      return NULL;
    }
  res->M = M;
  res->N = N;
  res->size = D * D * sizeof(float complex);
  if (!(res->data = malloc(M * N * res->size)))
    {
      sarerror_perror();
      return NULL;
    }
  for (i = 0; i < M; ++i)
    for (j = 0; j < N; ++j)
      {
	switch (D)
	  {
	    case 1:
	      *LOGDATA_WISHART_Log(res, i, j) = logf(SARDATA_ACCESS(sar, i, j, 0, 0));
	      break;
	    default:
#if defined(BLAS) && defined(LAPACK)
	      memcpy(LOGDATA_WISHART_Log(res, i, j),
		     &SARDATA_ACCESS(sar, i, j, 0, 0),
		     D * D * sizeof(float complex));
	      // Can't assume it's either sdp or hermitian
	      ldv = 1;
	      cgeev_("V", "N", &longD, LOGDATA_WISHART_Log(res, i, j), &longD,
		     E_C, V_C, &longD, NULL, &ldv,
		     work, &lwork, rwork, &info);
	      for (k = 0; k < D; ++k)
		for (l = 0; l < D; ++l)
		  LOGDATA_WISHART_Log(res, i, j)[D * k + l] = 0;
	      for (m = 0; m < D; ++m)
		{
		  E_C[m] = logf(crealf(E_C[m]));
		  for (k = 0; k < D; ++k)
		    for (l = 0; l < D; ++l)
		      {
			LOGDATA_WISHART_Log(res, i, j)[D * k + l] +=
			  E_C[m] * V_C[D * m + k] * conjf(V_C[D * l + m]);
		      }
		}
#else
	      sarerror_msg("Log distance requires BLAS and LAPACK to be installed");
	      sarerror_msg("Please install LAPACK, CBLAS, configure and recompile");
	      return NULL;
#endif
	  }
      }
  sardata_free(sar_norm);
  return res;
}

sarsimdata* logdata_wishart_free(sarsimdata* sarsimdata)
{
  if (sarsimdata)
    {
      if (sarsimdata->data)
	free(sarsimdata->data);
      free(sarsimdata);
    }
  return NULL;
}

float log_wishart(int D, float L, const void* C1, const void* C2)
 {
   int k, l;
   float res, diff;

   L = L;
   res = 0;
   for (k = 0; k < D; ++k)
     for (l = 0; l < D; ++l)
       {
	 diff = DATA_WISHART_Log(C1, k, l) - DATA_WISHART_Log(C2, k, l);
	 res += creal(diff * conjf(diff));
       }
   return res;
 }

 const sarsimfuncs sarsim_logwishart =
   { &logdata_wishart_create,
     &logdata_wishart_free,
     &log_wishart };

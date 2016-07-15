/*
** sarnlsar.c: CLI for the NL-SAR filter
**
** This file is part of NL-SAR Toolbox version 0.1.
**
** Copyright Charles-Alban Deledalle (2013)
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
** Started on  Wed Jul 24 14:44:53 2013 Charles-Alban Deledalle
** Last update Wed Jul 24 17:37:16 2013 Charles-Alban Deledalle
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include "tools/sarerror.h"
#include "data/sardata.h"
#include "data/iosar.h"
#include "data/ionetpbm.h"
#include "algos/nlsar/nlsar.h"

#define PI	3.141592653589793115997963468544
#define SQRT2	1.414213562373095145474621858739

float randn()
{
  return sqrtf(-2.0*logf((float) rand() / RAND_MAX)) *
    cosf(2.0 * PI * (float) rand() / RAND_MAX);
}

static int usage(const char* argv0)
{
  fprintf(stderr, "usage: %s filein.rat fileout.rat L [hW hP verbose noise.rat]\n\n", argv0);
  fprintf(stderr, "\t L \t\t input number of look\n");
  fprintf(stderr, "\t hW \t\t radius of the largest search window (default 12)\n");
  fprintf(stderr, "\t hP \t\t half width of the largest patches (default 5)\n");
  fprintf(stderr, "\t verbose \t display progress bars (default 1)\n");
  fprintf(stderr, "\t noise.rat \t image of noise to learn statistics (default iid L looks Wishart)\n");
  return 1;
}

int main(int argc, char* argv[])
{
  if (argc < 4)
    return usage(argv[0]);
  char* fn_in = argv[1];
  char* fn_out = argv[2];
  char* fn_noise = NULL;
  char* fn_outlook = strdup(argv[2]);
  int L, hW = 12, hP = 5, verbose = 1;
  int argi = 3;
  sardata* sar_nse;
  sardata* sar_nl;
  sardata* sar_noise;
  fltdata* look;
  rgbdata* look_rgb;
  int i, j, x, y, k, l, n;

  if (sscanf(argv[argi++], "%d", &L) != 1)
    return usage(argv[0]);
  if (argc >= 5)
    if (sscanf(argv[argi++], "%d", &hW) != 1)
      return usage(argv[0]);
  if (argc >= 6)
    if (sscanf(argv[argi++], "%d", &hP) != 1)
      return usage(argv[0]);
  if (argc >= 7)
    if (sscanf(argv[argi++], "%d", &verbose) != 1)
      return usage(argv[0]);
  if (argc >= 8)
    fn_noise = argv[argi++];
  argi++;

  if (verbose)
    printf("Load image\n");
  sar_nse = sardata_alloc();
  if (!(sar_nse = readsar(fn_in, sar_nse)))
    {
      sarerror_msg_msg("Cannot open file %s", fn_in);
      fprintf(stderr, "%s\n", sarerror);
      return 2;
    }
  if (fn_noise)
    {
      sar_noise = sardata_alloc();
      if (!(sar_noise = readsar(fn_noise, sar_noise)))
	{
	  sarerror_msg_msg("Cannot open file %s", fn_noise);
	  fprintf(stderr, "%s\n", sarerror);
	  return 2;
	}
    }
  else
    {
      if (!(sar_noise = sardata_alloc_size(128, 128, sar_nse->D)))
	{
	  sarerror_msg_msg("Cannot allocate memory");
	  fprintf(stderr, "%s\n", sarerror);
	  return 2;
	}
      float complex* z = malloc(sar_noise->D * sizeof(float complex));
      for (i = 0; i < 128; ++i)
	for (j = 0; j < 128; ++j)
	  {
	    for (k = 0; k < sar_noise->D; ++k)
	      for (l = 0; l < sar_noise->D; ++l)
		SARDATA_ACCESS(sar_noise, i, j, k, l) = 0;
	    for (n = 0; n < L; ++n)
	      {
		for (k = 0; k < sar_noise->D; ++k)
		  z[k] = (randn() + I * randn()) / SQRT2;
		for (k = 0; k < sar_noise->D; ++k)
		  for (l = 0; l < sar_noise->D; ++l)
		    SARDATA_ACCESS(sar_noise, i, j, k, l) += z[k] * conjf(z[l]);
	      }
	    for (k = 0; k < sar_noise->D; ++k)
	      for (l = 0; l < sar_noise->D; ++l)
		SARDATA_ACCESS(sar_noise, i, j, k, l) /= L;
	  }
      free(z);
    }
  sar_nl = nlsar(sar_nse,
		 L, hW, hP, sar_noise,
		 verbose, &look);
  if (!sar_nl)
    {
      sarerror_msg_msg("Cannot filter the image");
      fprintf(stderr, "%s\n", sarerror);
      return 2;
    }
  if (verbose)
    printf("Save image\n");
  if (!(writesar(fn_out, sar_nl)))
    {
      sarerror_msg_msg("Cannot create file %s", fn_out);
      fprintf(stderr, "%s\n", sarerror);
      return 2;
    }
  look_rgb = rgbdata_alloc_size(look->M, look->N);
  for (x = 0; x < look->M; ++x)
    for (y = 0; y < look->N; ++y)
      for (k = 0; k < 3; ++k)
	RGBDATA_ACCESS(look_rgb, x, y, k) =
	  255 * sqrt(FLTDATA_ACCESS(look, x, y, 0) / (2*hW+1) / (2*hW+1));
  fn_outlook = realloc(fn_outlook, strlen(fn_outlook) + 5);
  fn_outlook = strcat(fn_outlook, ".ppm");
  if (!(writeppm(look_rgb, fn_outlook)))
    {
      sarerror_msg_msg("Cannot create file %s", fn_outlook);
      fprintf(stderr, "%s\n", sarerror);
      return 2;
      }
  free(fn_outlook);
  sardata_free(sar_nse);
  sardata_free(sar_noise);
  sardata_free(sar_nl);
  fltdata_free(look);
  rgbdata_free(look_rgb);
  return 0;
}

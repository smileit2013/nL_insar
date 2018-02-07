/*
** sarnlsar.c: CLI for the NL-SAR filter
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
** Started on  Wed Jul 24 14:44:53 2013 Charles-Alban Deledalle
** Last update Fri Jul 22 13:34:56 2016 Charles-Alban Deledalle
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "tools/sarprintf.h"
#include "tools/sarerror.h"
#include "data/sardata.h"
#include "data/fltdata.h"
#include "data/iosar.h"
#include "data/ionetpbm.h"
#include "algos/nlsar/nlsar.h"

static int usage(const char* argv0)
{
  fprintf(stderr, "usage: %s filein fileout stats.precomp G guides ... gstats.precomp ... [verbose rho h enl.pgm]\n\n", argv0);
  fprintf(stderr, "\t noise.stats \t noise statistics (see sarnlstats)\n");
  fprintf(stderr, "\t verbose \t display progress bars (default 1)\n");
  fprintf(stderr, "\t rho \t\t bias reduction sensitivity (default 1.0)\n");
  fprintf(stderr, "\t h \t\t kernel bandwidth (default 1.0)\n");
  fprintf(stderr, "\t enl.pgm \t optional output image of estimated number of looks\n");
  return 1;
}

int main(int argc, char* argv[])
{
  if (argc < 7)
    return usage(argv[0]);
  char* fn_in = argv[1];
  char* fn_out = argv[2];
  int g, G;
  char*  fn_stats = argv[3];
  char** fn_gstats;
  char** fn_guides;
  char* fn_enl = NULL;
  int verbose = 1;
  float rho = 1.0;
  float h = 1.0;
  int argi = 5;
  sardata* input;
  sardata** guides;
  sardata* output = NULL;
  sarsimstats* stats = NULL;
  sarsimstats** gstats = NULL;
  fltdata* look = NULL;

  if (sscanf(argv[4], "%d", &G) != 1)
    return usage(argv[0]);
  fn_guides = malloc(G * sizeof(char*));
  fn_gstats  = malloc(G * sizeof(char*));
  for (g = 0; g < G; ++g)
    fn_guides[g] = argv[argi++];
  for (g = 0; g < G; ++g)
    fn_gstats[g] = argv[argi++];
  if (argc >= 6+2*G)
    if (sscanf(argv[argi++], "%d", &verbose) != 1)
      return usage(argv[0]);
  if (argc >= 7+2*G)
    if (sscanf(argv[argi++], "%f", &rho) != 1)
      return usage(argv[0]);
  if (argc >= 8+2*G)
    if (sscanf(argv[argi++], "%f", &h) != 1)
      return usage(argv[0]);
  if (argc >= 9+2*G)
    fn_enl = argv[argi++];
  argi++;
  input = sardata_alloc();
  if (!(input = sarread(fn_in, input)))
    {
      sarerror_msg_msg("Cannot open file %s", fn_in);
      fprintf(stderr, "%s\n", sarerror);
      return 2;
    }
  if (!(stats = sarnlstats_read(fn_stats)))
    {
      sarerror_msg_msg("Cannot open file %s", fn_stats);
      fprintf(stderr, "%s\n", sarerror);
      return 2;
    }
  guides = malloc(G * sizeof(sardata*));
  gstats  = malloc(G * sizeof(sarsimstats*));
  for (g = 0; g < G; ++g)
    {
      guides[g] = sardata_alloc();
      if (!(guides[g] = sarread(fn_guides[g], guides[g])))
	{
	  sarerror_msg_msg("Cannot open file %s", fn_guides[g]);
	  fprintf(stderr, "%s\n", sarerror);
	  return 2;
	}
      if (!(gstats[g] = sarnlstats_read(fn_gstats[g])))
	{
	  sarerror_msg_msg("Cannot open file %s", fn_gstats[g]);
	  fprintf(stderr, "%s\n", sarerror);
	  return 2;
	}
    }
  output = sardata_alloc();
  if (fn_enl)
    look = fltdata_calloc_size(input->M, input->N, 1);
  output = sarnlsar(input, output, stats, guides, gstats, G, 4, verbose, rho, h, look);
  if (!output)
    {
      fprintf(stderr, "%s\n", sarerror);
      return 2;
    }
  if (!(sarwrite(output, fn_out)))
    {
      sarerror_msg_msg("Cannot create file %s", fn_out);
      fprintf(stderr, "%s\n", sarerror);
      return 2;
    }
  if (look && !(pgmwrite_flt(look, fn_enl)))
    {
      sarerror_msg_msg("Cannot create file %s", fn_enl);
      fprintf(stderr, "%s\n", sarerror);
      return 2;
    }
  if (look)
    fltdata_free(look);
  sardata_free(input);
  sardata_free(output);
  for (g = 0; g < G; ++g)
    {
      sardata_free(guides[g]);
      sarnlstats_free(gstats[g]);
    }
  free(gstats);
  free(guides);
  free(fn_gstats);
  free(fn_guides);
  return 0;
}

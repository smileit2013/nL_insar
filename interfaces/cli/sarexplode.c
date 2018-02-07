/*
** sarjoin.c: CLI to split each channel of DxD complex images
**            into D^2 images
**
** This file is part of NL-SAR Toolbox version 0.9.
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
** Started on  Wed Jul 24 14:45:12 2013 Charles-Alban Deledalle
** Last update Wed Jul 24 14:47:22 2013 Charles-Alban Deledalle
*/

#include <stdio.h>
#include <stdlib.h>
#include "tools/sarerror.h"
#include "data/sardata.h"
#include "data/iosar.h"

int main(int argc, char* argv[])
{
  if (argc < 3)
    {
      fprintf(stderr, "usage: %s filein fileout1 [filein2 ... fileinN]\n", argv[0]);
      return 1;
    }
  int k;
  char* fn_out;
  int D2 = argc - 2;
  char* fn_in = argv[1];

  sardata* sar_in = sardata_alloc();
  if (!sar_in)
    {
      sarerror_msg_perror("Cannot allocate memory");
      fprintf(stderr, "%s\n", sarerror);
      return 2;
    }
  sar_in = sarread(fn_in, sar_in);
  if (sar_in->D * sar_in->D != D2)
    {
      sarerror_msg("Number %d of output images does not match number %d x %d of channels",
		   D2, sar_in->D, sar_in->D);
      fprintf(stderr, "%s\n", sarerror);
      return 2;
    }
  sardata** sar_out = malloc(D2 * sizeof(sardata*));
  for (k = 0; k < D2; ++k)
    sar_out[k] = sardata_alloc_size(sar_in->M, sar_in->N, 1);
  sar_out = sardata_explode(sar_in, sar_out, sar_in->D);
  if (!sar_out)
    {
      sarerror_msg_msg("Cannot explode data");
      fprintf(stderr, "%s\n", sarerror);
      return 2;
    }
  for (k = 0; k < D2; ++k)
    {
      fn_out = argv[2 + k];
      if (!sarwrite(sar_out[k], fn_out))
	{
	  sarerror_msg_msg("Cannot create file %s", fn_out);
	  fprintf(stderr, "%s\n", sarerror);
	  return 2;
	}
    }
  for (k = 0; k < D2; ++k)
    sardata_free(sar_out[k]);
  free(sar_out);
  sardata_free(sar_in);
  return 0;
}

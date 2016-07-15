/*
** iobin.c: I/O of SAR images in PolSARPro format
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
** Started on  Wed Jul 24 15:54:05 2013 Charles-Alban Deledalle
** Last update Wed Jul 24 15:54:09 2013 Charles-Alban Deledalle
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <errno.h>
#include "tools/sarerror.h"
#include "sardata.h"


sardata* binread_header(const char* dirname, sardata* sar)
{
    char filename[1024];
    char polarcase[1024];
    char polartype[1024];
    FILE *f;

    sprintf(filename, "%s/config.txt", dirname);
    if ((f = fopen(filename, "r")) == NULL)
      {
	sarerror_msg_perror("Cannot open config.txt file");
	return NULL;
      }
    if (fscanf(f, "Nrow\n") != 0 ||
	fscanf(f, "%d\n", &(sar->M)) != 1 ||
	fscanf(f, "---------\n") != 0 ||
	fscanf(f, "Ncol\n") != 0 ||
	fscanf(f, "%d\n", &(sar->N)) != 1 ||
	fscanf(f, "---------\n") != 0 ||
	fscanf(f, "PolarCase\n") != 0 ||
	fscanf(f, "%s\n", polarcase) != 1 ||
	fscanf(f, "---------\n") != 0 ||
	fscanf(f, "PolarType\n") != 0 ||
	fscanf(f, "%s\n", polartype) != 1)
      {
	sarerror_msg("Bad format in config.txt");
	return NULL;
      }
    fclose(f);

    sar->D = 0;
    if (!strcmp(polarcase, "monostatic") && !strcmp(polartype, "full"))
      sar->D = 3;
    if (!strcmp(polarcase, "bistatic") && !strcmp(polartype, "full"))
      sar->D = 4;
    if (!strcmp(polarcase, "monostatic") &&
	(!strcmp(polartype, "pp1") || !strcmp(polartype, "pp2") || !strcmp(polartype, "pp3")))
      sar->D = 2;
    if (sar->D == 0)
      {
	sarerror_msg("Case %s, %s not implemented", polarcase, polartype);
	return NULL;
      }
    return sar;
}

sardata* binread_extract(const char* dirname, sardata* sar,
			 long int xoffset, long int yoffset,
			 long int width, long int height)
{
  char filename[1024];
  unsigned long int old_size, total_size, target_size;
  FILE* f;
  int i, j, k ,l;

  old_size = sar->M * sar->N * sar->D * sar->D;
  if (!(sar = binread_header(dirname, sar)))
    return NULL;

  if (xoffset + width > sar->M || yoffset + height > sar->N)
    {
      sarerror_msg("Limits out of bounds");
      return NULL;
    }
  if (width < 0)
    width = sar->M - xoffset;
  if (height < 0)
    height = sar->N - yoffset;
  int filewidth = sar->M;
  int fileheight = sar->N;
  sar->M = width;
  sar->N = height;

  total_size = sar->M * sar->N * sar->D * sar->D;
  total_size = total_size;
  target_size = width * height * sar->D * sar->D;
  if (old_size != target_size)
    if (!(sar->array = realloc(sar->array, target_size * sizeof(float complex))))
      {
	sarerror_msg_perror("Cannot allocate array field");
	return NULL;
      }
  for (i = 0; i < width; ++i)
    for (j = 0; j < height; ++j)
      for (k = 0; k < sar->D; ++k)
	for (l = k; l < sar->D; ++l)
	  SARDATA_ACCESS(sar, i, j, k, l) = 0;
  for (k = 0; k < sar->D; ++k)
    for (l = k; l < sar->D; ++l)
      {
	if (l == k)
	  sprintf(filename, "%s/C%d%d.bin", dirname, k + 1, l + 1);
	else
	  sprintf(filename, "%s/C%d%d_real.bin", dirname, k + 1, l + 1);
	if (!(f = fopen(filename, "r")))
	  {
	    sarerror_msg_perror("Cannot open %s file", filename);
	    return NULL;
	  }
	fseek(f, (xoffset * fileheight + yoffset) * sizeof(float), SEEK_CUR);
	for (i = 0; i < width; ++i)
	  {
	    for (j = 0; j < height; ++j)
	      if (fread(&SARDATA_ACCESS(sar, i, j, k, l), sizeof(float), 1, f) != 1)
		{
		  sarerror_msg("Cannot read data in %s file", filename);
		  return NULL;
		}
	    if (i + xoffset < filewidth - 1)
	      fseek(f, (fileheight - height) * sizeof(float), SEEK_CUR);
	  }
	fclose(f);
	if (l > k)
	  {
	    sprintf(filename, "%s/C%d%d_imag.bin", dirname, k + 1, l + 1);
	    if (!(f = fopen(filename, "r")))
	      {
		sarerror_msg_perror("Cannot open %s file", filename);
		return NULL;
	      }
	    fseek(f, (xoffset * fileheight + yoffset) * sizeof(float), SEEK_CUR);
	    for (i = 0; i < width; ++i)
	      {
		for (j = 0; j < height; ++j)
		  {
		    if (fread(((float*) &SARDATA_ACCESS(sar, i, j, k, l)) + 1, sizeof(float), 1, f) != 1)
		      {
			sarerror_msg("Cannot read data in %s file", filename);
			return NULL;
		      }
		    SARDATA_ACCESS(sar, i, j, l, k) = conjf(SARDATA_ACCESS(sar, i, j, k, l));
		  }
		if (i + xoffset < filewidth - 1)
		  fseek(f, (fileheight - height) * sizeof(float), SEEK_CUR);
	      }
	    fclose(f);
	  }
      }
  return sar;
}

sardata* binread(const char* dirname, sardata* sar)
{
  return binread_extract(dirname, sar, 0, 0, -1, -1);
}

int binwrite(const sardata* sar, const char* dirname)
{
  char filename[1024];
  FILE* f;
  int i, j, k ,l;

  if (mkdir(dirname, S_IRWXU) == -1 && errno != EEXIST)
    {
      sarerror_perror();
      return 0;
    }
  sprintf(filename, "%s/config.txt", dirname);
  if ((f = fopen(filename, "w")) == NULL)
    {
      sarerror_msg_perror("Cannot create config.txt file");
      return 0;
    }
  char* polarcase = "unknown";
  char* polartype = "unknown";
  if (sar->D == 3)
    {
      polarcase = "monostatic";
      polartype = "full";
    }
  if (sar->D == 4)
    {
      polarcase = "bistatic";
      polartype = "full";
    }
  if (sar->D == 2)
    {
      polarcase = "monostatic";
      polartype = "pp2";
    }
  fprintf(f, "Nrow\n");
  fprintf(f, "%d\n", sar->M);
  fprintf(f, "---------\n");
  fprintf(f, "Ncol\n");
  fprintf(f, "%d\n", sar->N);
  fprintf(f, "---------\n");
  fprintf(f, "PolarCase\n");
  fprintf(f, "%s\n", polarcase);
  fprintf(f, "---------\n");
  fprintf(f, "%s\n", polartype);
  fprintf(f, "full\n");
  fclose(f);

  for (k = 0; k < sar->D; ++k)
    for (l = k; l < sar->D; ++l)
      {
	if (l == k)
	  sprintf(filename, "%s/C%d%d.bin", dirname, k + 1, l + 1);
	else
	  sprintf(filename, "%s/C%d%d_real.bin", dirname, k + 1, l + 1);
	if (!(f = fopen(filename, "w")))
	  {
	    sarerror_msg_perror("Cannot create %s file", filename);
	    return 0;
	  }
	for (i = 0; i < sar->M; ++i)
	  for (j = 0; j < sar->N; ++j)
	    fwrite(&SARDATA_ACCESS(sar, i, j, k, l), sizeof(float), 1, f);
	fclose(f);
	if (l > k)
	  {
	    sprintf(filename, "%s/C%d%d_imag.bin", dirname, k + 1, l + 1);
	    if (!(f = fopen(filename, "w")))
	      {
		sarerror_msg_perror("Cannot create %s file", filename);
		return 0;
	      }
	    for (i = 0; i < sar->M; ++i)
	      for (j = 0; j < sar->N; ++j)
		fwrite(((float*)&SARDATA_ACCESS(sar, i, j, k, l)) + 1, sizeof(float), 1, f);
	    fclose(f);
	  }
      }
  return 1;
}


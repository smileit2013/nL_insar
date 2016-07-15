/*
** iosar.c: I/O of SAR images files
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
** Started on  Wed Jul 24 15:53:11 2013 Charles-Alban Deledalle
** Last update Wed Jul 24 15:53:15 2013 Charles-Alban Deledalle
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "sardata.h"
#include "iorat.h"
#include "iobin.h"
#include "iosar.h"
#include "ioxima.h"

sardata* sarread(const char* filename, sardata* sar)
{
  int length;

  length = strlen(filename);
  if (length >= 4 && !strcasecmp(filename + length - 4, ".rat"))
    return ratread(filename, sar);
  if (length >= 4 && !strcasecmp(filename + length - 4, ".cxf"))
    return cxfread(filename, sar);
  if (length >= 4 && !strcasecmp(filename + length - 4, ".imf"))
    return imfread(filename, sar);
  if (length >= 4 && !strcasecmp(filename + length - 4, ".imw"))
    return imwread(filename, sar);
  return binread(filename, sar);
}

sardata* sarread_extract(const char* filename, sardata* sar,
			 long int xoffset, long int yoffset,
			 long int width, long int height)
{
  int length;

  length = strlen(filename);
  if (length >= 4 && !strcasecmp(filename + length - 4, ".rat"))
    return ratread_extract(filename, sar,
			   xoffset, yoffset,
			   width, height);
  if (length >= 4 && !strcasecmp(filename + length - 4, ".cxf"))
    return cxfread_extract(filename, sar,
			   xoffset, yoffset,
			   width, height);
  if (length >= 4 && !strcasecmp(filename + length - 4, ".imf"))
    return imfread_extract(filename, sar,
			   xoffset, yoffset,
			   width, height);
  if (length >= 4 && !strcasecmp(filename + length - 4, ".imw"))
    return imwread_extract(filename, sar,
			   xoffset, yoffset,
			   width, height);
  return binread_extract(filename, sar,
			 xoffset, yoffset,
			 width, height);
}

sardata* sarread_header(const char* filename, sardata* sar)
{
  int length;

  length = strlen(filename);
  if (length >= 4 && !strcasecmp(filename + length - 4, ".rat"))
    return ratread_header(filename, sar);
  if (length >= 4 &&
      (!strcasecmp(filename + length - 4, ".cxf") ||
       !strcasecmp(filename + length - 4, ".imf") ||
       !strcasecmp(filename + length - 4, ".imw")))
    return ximaread_header(filename, sar);
  return binread_header(filename, sar);
}

int sarwrite(const sardata* sar, const char* filename)
{
  int length;

  length = strlen(filename);
  if (length >= 4 && !strcasecmp(filename + length - 4, ".rat"))
    return ratwrite(sar, filename);
  return binwrite(sar, filename);
}


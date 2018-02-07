/*
** nlsar.h: declaration of the NL-SAR filter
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
** Started on  Wed Jul 24 15:45:20 2013 Charles-Alban Deledalle
** Last update Fri Jul 15 10:12:05 2016 Charles-Alban Deledalle
*/

#ifndef NLSAR_H_
# define NLSAR_H_

# include "data/sardata.h"
# include "data/fltdata.h"
# include "sarsimstats.h"

sardata*	sarnlsar(const sardata*			input,
			 sardata*			output,
			 const sarsimstats*		statssim,
			 sardata** const		guides,
			 sarsimstats** const		gstatssim,
			 int				G,
			 int n_args, ...
			 // int verbose = 1,
			 // float h = 1,
			 // fltdata* lookmap = NULL,
			 // fltdata* hWmap = NULL,
			 // fltdata* hPmap = NULL,
			 // fltdata* Smap = NULL,
			 );

fltdata*	sargetweights(const sardata* input,
			      fltdata* outweights,
			      const sarsimstats* const		stats,
			      int x, int y,
			      int hW, int hP, int S, float alpha);

#endif //NLSAR_H_


/*
** matrixtools.h: declarations for matrix calculus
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
** Started on  Wed Jul 24 16:06:50 2013 Charles-Alban Deledalle
** Last update Wed Jul 24 16:06:53 2013 Charles-Alban Deledalle
*/

#ifndef MATRIXTOOLS_H_
# define MATRIXTOOLS_H_

# include <sys/types.h>
# include <complex.h>

# ifdef LAPACK
int cpotrf_(const char* uplo, long int* n, float complex* a,
	    long int* lda, long int* info);
void cgeev_(char* jobvl, char* jobvr, long int* n, float complex* a,
	    long int* lda, float complex* w,
	    float complex* vl, long int* ldvl, float complex* vr, long int* ldvr,
	    float complex* work, long int* lwork, float* rwork, long int* info );
int cgetrf_(long int*, long int*, float complex*, long int*, int*, long int*);
int cgetri_(long int*, float complex*, long int*, int*, float complex*, int*, long int*);
# endif

# ifdef BLAS
int cgemm_(char *, char *, long int *, long int *, long int *,
	   float complex *, const float complex *, long int *,
	   const float complex *, long int *, const float complex *,
	   float complex *, long int *);
int ctrsm_(char *side, char *uplo, char *transa, char *diag,
	   long int *m, long int *n,
	   float complex *alpha, const float complex *a, long int *lda,
	   float complex *b, long int *ldb);
# endif

# define MATRIX_ACCESS(matrix, D, k, l)		\
  ((matrix)[((k)) * (D) + (l)])

float trace(int D, const float complex* C);
float det(int D, const float complex* C);
float complex trace_C1_C2(int D,
			  const float complex* C1,
			  const float complex* C2);
float complex trace_invC1_C2(int D,
			     const float complex* C1,
			     const float complex* C2);
float norm2_logspectrum_C1_C2(int D,
			      const float complex* C1,
			      const float complex* C2);

#endif //!MATRIXTOOLS_H_

#include <iostream>
#include <algorithm>
#include <math.h>

extern "C" {
#include "data/fltdata.h"
#include "tools/sarerror.h"
}

#include "bm3d/bm3d.h"
#include "bm3d/utilities.h"
#include "bm3d/lib_transforms.h"

#define YUV       0
#define YCBCR     1
#define OPP       2
#define RGB       3
#define DCT       4
#define BIOR      5
#define HADAMARD  6

using namespace std;

extern "C" {

fltdata* bm3d(const fltdata* y, fltdata* x, float sig)
{
#ifndef FFTW3F
  y = y;
  x = x;
  sig = sig;
  sarerror_msg("Using BM3D requires to be compiled with FFTW3F");
  return NULL;
#else
  vector<float> img_noisy, img_basic, img_denoised;
  unsigned width = y->M;
  unsigned height = y->N;
  unsigned chnls = 1;
  unsigned k;

  const bool     useSD_1      = false;
  const bool     useSD_2      = false;
  const unsigned tau_2D_hard  = BIOR;
  const unsigned tau_2D_wien  = DCT;
  unsigned       wh           = (unsigned) width * height;
  unsigned       whc          = (unsigned) wh * chnls;

  float min = INFINITY;
  float max = -INFINITY;
  float ratio, tau;
  for (k = 0; k < wh; ++k)
    {
      if (y->array[k] < min)
	min = y->array[k];
      if (y->array[k] > max)
	max = y->array[k];
    }
  // Rescale input as if it was encode on 8bits
  tau = 255 * sig / (max - min);
  if (tau > 39)
    ratio = 39 / tau;
  else
    ratio = 1;
  img_noisy.resize(whc);
  for (k = 0; k < wh; ++k)
    img_noisy[k] = 255 * ratio * (y->array[k] - min) / (max - min);
  // Process image
  if (run_bm3d(ratio * tau, img_noisy, img_basic, img_denoised, width, height, chnls,
	       useSD_1, useSD_2, tau_2D_hard, tau_2D_wien, RGB)
      != EXIT_SUCCESS)
    return NULL;
  // Rescale input back into its original range
  for (k = 0; k < wh; ++k)
    {
      x->array[k] = (max - min) * img_denoised[k] / (255 * ratio) + min;
      if (isnan(x->array[k]))
	x->array[k] = 0;
    }
  return x;
#endif
}

}

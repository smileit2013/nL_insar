#include <stdlib.h>
#include <math.h>
#include "spirale.h"

#ifdef SPIRALESQUARE
void spirale(int hW, int2* shifts, int* lengths)
{
  int idx, k, x, y;

  idx = 0;
  for (k = 0; k <= hW; ++k)
    {
      for (x = -k; x <= k; ++x)
	{
	  shifts[idx][0] = x;
	  shifts[idx][1] = -k;
	  idx = idx + 1;
	}
      for (y = (-k+1); y <= k; ++y)
	{
	  shifts[idx][0] = k;
	  shifts[idx][1] = y;
	  idx = idx + 1;
	}
      for (x = (k-1); x >= -k; --x)
	{
	  shifts[idx][0] = x;
	  shifts[idx][1] = k;
	  idx = idx + 1;
	}
      for (y = (k-1); y >= (-k+1); --y)
	{
	  shifts[idx][0] = -k;
	  shifts[idx][1] = y;
	  idx = idx + 1;
	}
      lengths[k] = idx;
    }
}
#else
# define PI (3.14159265358979311599796346854419)

void spirale(int hW, int2* shifts, int* lengths)
{
  float cx, cy;
  int idx, k, s, x, y;
  char* mask;

  mask = calloc((2*hW+3)*(2*hW+3), sizeof(char));

  idx = 0;
  for (k = 0; k <= hW; ++k)
    {
      if (k == 0)
	{
	  mask[(hW+2)*(2*hW+3)+(hW+2)] = 1;
	  shifts[idx][0] = 0;
	  shifts[idx][1] = 0;
	  idx = idx + 1;
	}
      else
	for (s = 0; s < 8*k; ++s)
	  {
	    cx = k * cosf(((float) s) / (8*k) * 2 * PI);
	    cy = k * sinf(((float) s) / (8*k) * 2 * PI);
	    x = roundf(cx);
	    y = roundf(cy);
	    if (!mask[(x+hW+2)*(2*hW+3)+(y+hW+2)] &&
		(k-0.5)*(k-0.5) < x*x+y*y && x*x+y*y <= (k+0.5)*(k+0.5))
	      {
		mask[(x+hW+2)*(2*hW+3)+(y+hW+2)] = 1;
		shifts[idx][0] = x;
		shifts[idx][1] = y;
		idx = idx + 1;
	      }
	    for (x = floorf(cx); x <= ceilf(cx); ++x)
	      for (y = floorf(cy); y <= ceilf(cy); ++y)
		{
		  if (!mask[(x+hW+2)*(2*hW+3)+(y+hW+2)] &&
		      (k-0.5)*(k-0.5) < x*x+y*y && x*x+y*y <= (k+0.5)*(k+0.5))
		    {
		      mask[(x+hW+2)*(2*hW+3)+(y+hW+2)] = 1;
		      shifts[idx][0] = x;
		      shifts[idx][1] = y;
		      idx = idx + 1;
		    }
		}
	  }
      lengths[k] = idx;
    }
  free(mask);
}
#endif //!SPIRALESQUARE

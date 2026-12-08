/****************************************************************************
  Generic growable array: see array.h.
****************************************************************************/

#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include "array.h"

void *array_grow(void *items, int *cap, int need, size_t size) {
  int old = *cap, n = old ? old : 8;

  if (need <= old)
    return items;
  while (n < need && n <= INT_MAX / 2)
    n *= 2;
  if (n < need || (size_t)n > SIZE_MAX / size
      || !(items = realloc(items, (size_t)n * size))) {
    fprintf(stderr, "kc: out of memory\n");
    exit(1);
  }
  memset((char *)items + (size_t)old * size, 0, (size_t)(n - old) * size);
  *cap = n;
  return items;
}

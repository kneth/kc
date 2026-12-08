/****************************************************************************
  Generic growable array.

    typedef ARRAY(SpecCoeff) SpecCoeffArray;
    SpecCoeffArray a = {0};          a zeroed array is a valid empty array
    SpecCoeff *c = array_add(a);     appends a zeroed element
    ... a.items[i], i < a.len ...
    array_free(a);

  Each ARRAY(T) is a distinct struct type, so give each element type one
  typedef. The macros evaluate A more than once: it must not have side
  effects. Pointers into items, including those array_add returns, are
  invalid after the next array_add on the same array.
****************************************************************************/

#ifndef _ARRAY_
#define _ARRAY_

#include <stdlib.h>

#define ARRAY(T) struct { T *items; int len, cap; }

/* Appends a zeroed element to A and returns a pointer to it. */
#define array_add(a) \
  ((a).items = array_grow((a).items, &(a).cap, (a).len + 1, sizeof *(a).items), \
   &(a).items[(a).len++])

#define array_free(a) (free((a).items), (a).items = NULL, (a).len = (a).cap = 0)

/* Grows ITEMS, of *CAP elements of SIZE bytes, to hold at least NEED
   elements, zeroes the new slots and returns the possibly moved pointer.
   Exits with "kc: out of memory" if that fails. */
extern void *array_grow(void *items, int *cap, int need, size_t size);

#endif /* _ARRAY_ */

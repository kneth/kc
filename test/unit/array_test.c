#include "unit.h"
#include "../../src/array.h"

typedef ARRAY(int) IntArray;

struct pair { int a; double b; };
typedef ARRAY(struct pair) PairArray;

TEST(grows_and_keeps_contents) {
  IntArray a = {0};

  for (int i = 0; i < 100; i++)
    *array_add(a) = i;
  CHECK_INT(a.len, 100);
  CHECK_INT(a.cap, 128);
  for (int i = 0; i < a.len; i++)
    CHECK_INT(a.items[i], i);
  array_free(a);
}

TEST(new_slots_are_zero) {
  PairArray a = {0};

  for (int i = 0; i < 20; i++) {
    struct pair *p = array_add(a);
    CHECK_INT(p->a, 0);
    CHECK_DBL(p->b, 0.0, 0.0);
  }
  array_free(a);
  CHECK(a.items == NULL);
  CHECK_INT(a.len, 0);
  CHECK_INT(a.cap, 0);
}

UNIT_MAIN(grows_and_keeps_contents, new_slots_are_zero)

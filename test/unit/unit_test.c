/* Tests of the unit-test framework itself. */

#include "unit.h"

TEST(passing_checks) {
  CHECK(1 + 1 == 2);
  CHECK_INT(2 + 2, 4);
  CHECK_INT(-1, -1);
  CHECK_DBL(0.1 + 0.2, 0.3, 1e-15);
  CHECK_DBL(1.0, 1.5, 0.5); /* the tolerance is inclusive */
  CHECK_STR("kc", "kc");
  CHECK_STR(NULL, NULL);
}

/* Prints five failures on purpose: each macro must count one failure, and a
   failed check must not stop the test. */
TEST(failed_checks_are_counted) {
  CHECK(1 == 2);
  CHECK_INT(1, 2);
  CHECK_DBL(1.0, 1.1, 0.01);
  CHECK_STR("kc", "ck");
  CHECK_STR("kc", NULL);
  int failed = unit_failed;
  unit_failed = 0;
  CHECK_INT(failed, 5);
}

UNIT_MAIN(passing_checks, failed_checks_are_counted)

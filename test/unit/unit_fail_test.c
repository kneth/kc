/* Registered with WILL_FAIL: proves that a failed check makes the run exit
   non-zero. */

#include "unit.h"

TEST(check_fails) {
  CHECK_INT(1, 2);
}

UNIT_MAIN(check_fails)

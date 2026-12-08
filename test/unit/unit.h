/*
  Minimal unit-test framework: see "Unit tests" in README.md.

  TEST(name) { ... }      defines a test case
  CHECK(cond)             CHECK_INT(a, b)  CHECK_DBL(a, b, tol)  CHECK_STR(a, b)
  UNIT_MAIN(name, ...)    runs the listed cases, or those named on the command
                          line, and exits non-zero if any check failed

  A failed check prints "file:line: expr failed (got ...)" and the test goes on.
*/

#ifndef KC_UNIT_H
#define KC_UNIT_H

#include <stdio.h>
#include <string.h>

struct unit_case { const char *name; void (*run)(void); };

static int unit_failed; /* failed checks so far */

/* NAME is a one-element array, so it decays to a pointer in UNIT_MAIN's list. */
#define TEST(name) \
  static void name##_run(void); \
  static const struct unit_case name[1] = {{#name, name##_run}}; \
  static void name##_run(void)

#define CHECK(c) unit_check(!!(c), __FILE__, __LINE__, #c)
#define CHECK_INT(a, b) unit_check_int((a), (b), __FILE__, __LINE__, #a " == " #b)
#define CHECK_DBL(a, b, tol) unit_check_dbl((a), (b), (tol), __FILE__, __LINE__, #a " == " #b)
#define CHECK_STR(a, b) unit_check_str((a), (b), __FILE__, __LINE__, #a " == " #b)

#define UNIT_MAIN(...) \
  int main(int argc, char **argv) { \
    const struct unit_case *cases[] = {__VA_ARGS__}; \
    return unit_main(cases, (int)(sizeof cases / sizeof *cases), argc, argv); \
  }

/* Counts a failure and prints its location; the caller ends the line. */
static inline void unit_fail(const char *file, int line, const char *expr) {
  const char *base = strrchr(file, '/');
  printf("%s:%d: %s failed", base ? base + 1 : file, line, expr);
  unit_failed++;
}

static inline void unit_check(int ok, const char *file, int line, const char *expr) {
  if (!ok) {
    unit_fail(file, line, expr);
    printf("\n");
  }
}

static inline void unit_check_int(long long got, long long want, const char *file, int line, const char *expr) {
  if (got != want) {
    unit_fail(file, line, expr);
    printf(" (got %lld)\n", got);
  }
}

static inline void unit_check_dbl(double got, double want, double tol, const char *file, int line, const char *expr) {
  if (!(got - want <= tol && want - got <= tol)) { /* also fails on NaN */
    unit_fail(file, line, expr);
    printf(" (got %.17g, tolerance %g)\n", got, tol);
  }
}

static inline void unit_check_str(const char *got, const char *want, const char *file, int line, const char *expr) {
  if (got && want ? strcmp(got, want) != 0 : got != want) {
    unit_fail(file, line, expr);
    if (got) printf(" (got \"%s\")\n", got);
    else printf(" (got NULL)\n");
  }
}

static inline const struct unit_case *unit_find(const struct unit_case *const *cases, int n, const char *name) {
  for (int i = 0; i < n; i++)
    if (strcmp(cases[i]->name, name) == 0) return cases[i];
  return NULL;
}

static inline int unit_main(const struct unit_case *const *cases, int n, int argc, char **argv) {
  int run = 0;
  if (argc == 1) {
    for (int i = 0; i < n; i++, run++) cases[i]->run();
  }
  for (int i = 1; i < argc; i++) {
    const struct unit_case *c = unit_find(cases, n, argv[i]);
    if (c) {
      c->run();
      run++;
    } else {
      printf("unknown test case: %s\n", argv[i]);
      unit_failed++;
    }
  }
  printf("cases run: %d, failures: %d\n", run, unit_failed);
  return unit_failed != 0;
}

#endif

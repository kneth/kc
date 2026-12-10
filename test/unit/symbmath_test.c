/* Tests of the expression trees in src/symbmath.c. Each test ends with
   expr_free_all, so the next one starts from an empty arena. */

#include <math.h>
#include <stdlib.h>
#include "unit.h"
#include "../../src/symbmath.h"

#define TOL 1e-12

static expr_t x, y;

static void vars(void) {
  x = expr_var("x");
  y = expr_var("y");
}

/* Value of t with x = v. */
static double at(expr_t t, double v) {
  return expr_eval(expr_subst_var(t, "x", v));
}

static char buf[1024];

/* Writes t into buf as expr_print writes it in mode (1 Fortran, 2 Pascal,
   3 C), starting in column start, and returns its count of line breaks. */
static int print_count(expr_t t, int mode, int start) {
  FILE *f = fmemopen(buf, sizeof buf, "w");
  int breaks = expr_print(t, mode, start, f);
  fclose(f);
  return breaks;
}

/* t as expr_print writes it, as for print_count. */
static const char *printed_at(expr_t t, int mode, int start) {
  print_count(t, mode, start);
  return buf;
}

static const char *printed(expr_t t, int mode) {
  return printed_at(t, mode, 0);
}

TEST(operators_evaluate) {
  vars();
  expr_t a = expr_const(3.0), b = expr_const(4.0);
  CHECK_DBL(expr_eval(a), 3.0, 0.0);
  CHECK_DBL(expr_eval(expr_add(a, b)), 7.0, 0.0);
  CHECK_DBL(expr_eval(expr_sub(a, b)), -1.0, 0.0);
  CHECK_DBL(expr_eval(expr_mul(a, b)), 12.0, 0.0);
  CHECK_DBL(expr_eval(expr_div(a, b)), 0.75, 0.0);
  CHECK_DBL(expr_eval(expr_pow(a, b)), 81.0, 0.0);
  CHECK_DBL(expr_eval(expr_neg(a)), -3.0, 0.0);
  /* The same with a variable, so nothing is folded at construction. */
  CHECK_DBL(at(expr_add(x, b), 3.0), 7.0, 0.0);
  CHECK_DBL(at(expr_sub(x, b), 3.0), -1.0, 0.0);
  CHECK_DBL(at(expr_mul(x, b), 3.0), 12.0, 0.0);
  CHECK_DBL(at(expr_div(x, b), 3.0), 0.75, 0.0);
  CHECK_DBL(at(expr_pow(x, b), 3.0), 81.0, 0.0);
  CHECK_DBL(at(expr_neg(x), 3.0), -3.0, 0.0);
  expr_free_all();
}

/* Every function applied to u = 2x: its value at x, and its derivative
   by x from the known closed form, so the chain rule is covered too. */
TEST(functions_evaluate_and_derive) {
  vars();
  const double u = 0.6; /* in the domain of every function but acosh */
  const double w = 1.6; /* acosh needs u > 1 */
  const struct {
    expr_func_t fun;
    double (*libm)(double);
    double arg, du, tol; /* u, du/dx at x = u/2, tolerance of du */
  } cases[] = {
    {Exp,   exp,   u, 2 * exp(u), TOL},
    {Sin,   sin,   u, 2 * cos(u), TOL},
    {Cos,   cos,   u, -2 * sin(u), TOL},
    {Tan,   tan,   u, 2 / (cos(u) * cos(u)), TOL},
    {Ln,    log,   u, 2 / u, TOL},
    /* symbmath uses 0.4342944819 for 1/ln(10). */
    {Log,   log10, u, 2 / (u * log(10.0)), 1e-10},
    {Cosh,  cosh,  u, 2 * sinh(u), TOL},
    {Sinh,  sinh,  u, 2 * cosh(u), TOL},
    {Tanh,  tanh,  u, 2 / (cosh(u) * cosh(u)), TOL},
    {Asin,  asin,  u, 2 / sqrt(1 - u * u), TOL},
    {Acos,  acos,  u, -2 / sqrt(1 - u * u), TOL},
    {Atan,  atan,  u, 2 / (1 + u * u), TOL},
    {Acosh, acosh, w, 2 / sqrt(w * w - 1), TOL},
    {Asinh, asinh, u, 2 / sqrt(u * u + 1), TOL},
    {Atanh, atanh, u, 2 / (1 - u * u), TOL},
  };

  for (size_t i = 0; i < sizeof cases / sizeof *cases; i++) {
    expr_t t = expr_apply_func(cases[i].fun, expr_mul(expr_const(2.0), x));
    int failed = unit_failed;
    double x0 = cases[i].arg / 2;
    CHECK_DBL(at(t, x0), cases[i].libm(cases[i].arg), TOL);
    CHECK_DBL(at(expr_derive(t, "x"), x0), cases[i].du, cases[i].tol);
    if (unit_failed > failed) printf("  in case %zu\n", i);
  }
  expr_free_all();
}

TEST(operators_derive) {
  vars();
  const double v = 0.7;
  const double f = sin(v), df = cos(v), g = exp(v), dg = exp(v);
  expr_t F = expr_apply_func(Sin, x), G = expr_apply_func(Exp, x);

  CHECK_DBL(at(expr_derive(x, "x"), v), 1.0, 0.0);
  CHECK_DBL(at(expr_derive(y, "x"), v), 0.0, 0.0);
  CHECK_DBL(at(expr_derive(expr_const(5.0), "x"), v), 0.0, 0.0);
  CHECK_DBL(at(expr_derive(expr_add(F, G), "x"), v), df + dg, TOL);
  CHECK_DBL(at(expr_derive(expr_sub(F, G), "x"), v), df - dg, TOL);
  CHECK_DBL(at(expr_derive(expr_mul(F, G), "x"), v), df * g + f * dg, TOL);
  CHECK_DBL(at(expr_derive(expr_div(F, G), "x"), v), (df * g - f * dg) / (g * g), TOL);
  CHECK_DBL(at(expr_derive(expr_pow(F, G), "x"), v),
            pow(f, g) * (dg * log(f) + g * df / f), TOL);
  CHECK_DBL(at(expr_derive(expr_neg(F), "x"), v), -df, TOL);
  CHECK_DBL(at(expr_derive(expr_pow(x, expr_const(3.0)), "x"), v), 3 * v * v, TOL);
  CHECK_DBL(at(expr_derive(expr_pow(expr_const(2.0), x), "x"), v),
            pow(2.0, v) * log(2.0), TOL);
  /* Partial derivative: y is a constant for d/dx. */
  expr_t xy = expr_derive(expr_mul(x, y), "x");
  CHECK_DBL(expr_eval(expr_subst_var(xy, "y", 4.0)), 4.0, 0.0);
  expr_free_all();
}

TEST(error_status) {
  vars();
  expr_eval(expr_const(1.0));
  CHECK_INT(expr_get_error(), EXPR_OK);
  expr_eval(expr_add(x, expr_const(1.0)));
  CHECK_INT(expr_get_error(), EXPR_NO_EVAL);
  expr_eval(expr_apply_func(Sin, x));
  CHECK_INT(expr_get_error(), EXPR_NO_EVAL);
  expr_eval(expr_neg(expr_add(x, y)));
  CHECK_INT(expr_get_error(), EXPR_NO_EVAL);
  expr_eval(expr_subst_var(expr_add(x, expr_const(1.0)), "x", 2.0));
  CHECK_INT(expr_get_error(), EXPR_OK);
  expr_eval(NULL);
  CHECK_INT(expr_get_error(), EXPR_NO_EXPR);
  expr_free_all();
}

TEST(substitution) {
  vars();
  expr_t t = expr_add(expr_mul(x, x), expr_apply_func(Exp, x)); /* x*x + exp(x) */

  CHECK_DBL(at(t, 3.0), 9.0 + exp(3.0), TOL);
  CHECK(expr_subst_var(t, "z", 1.0) == t);   /* absent: the same tree */

  expr_t s = expr_subst_expr(t, "x", expr_add(y, expr_const(1.0))); /* x := y+1 */
  expr_eval(s);
  CHECK_INT(expr_get_error(), EXPR_NO_EVAL);
  CHECK_DBL(expr_eval(expr_subst_var(s, "y", 2.0)), 9.0 + exp(3.0), TOL);

  /* The result is reduced again. */
  CHECK_STR(printed(expr_subst_var(expr_mul(x, y), "x", 0.0), 3), "0.000000e+00");
  CHECK_STR(printed(expr_subst_expr(expr_sub(x, y), "y", x), 3), "0.000000e+00");
  expr_free_all();
}

TEST(simplification) {
  vars();
  CHECK_STR(printed(expr_add(x, expr_const(0.0)), 3), "x");
  CHECK_STR(printed(expr_add(expr_const(0.0), x), 3), "x");
  CHECK_STR(printed(expr_mul(x, expr_const(1.0)), 3), "x");
  CHECK_STR(printed(expr_mul(expr_const(0.0), x), 3), "0.000000e+00");
  CHECK_STR(printed(expr_sub(x, x), 3), "0.000000e+00");
  CHECK_STR(printed(expr_div(x, x), 3), "1.000000e+00");
  CHECK_STR(printed(expr_pow(x, expr_const(1.0)), 3), "x");
  CHECK_STR(printed(expr_pow(x, expr_const(0.0)), 3), "1.000000e+00");
  CHECK_STR(printed(expr_mul(expr_const(2.0), expr_add(expr_const(1.0), expr_const(2.0))), 3),
            "6.000000e+00");
  CHECK_STR(printed(expr_neg(expr_neg(x)), 3), "x");
  CHECK_STR(printed(expr_add(x, expr_neg(y)), 3), "(x-y)");
  CHECK_STR(printed(expr_sub(x, expr_neg(y)), 3), "(x+y)");
  CHECK_STR(printed(expr_mul(x, expr_const(2.0)), 3), "(2.000000e+00*x)");
  CHECK_STR(printed(expr_mul(expr_const(2.0), expr_mul(expr_const(3.0), x)), 3),
            "(6.000000e+00*x)");
  /* Never -0, which C prints as -0.000000e+00. */
  CHECK_STR(printed(expr_sub(expr_const(0.0), expr_const(0.0)), 3), "0.000000e+00");
  expr_free_all();
}

TEST(printing) {
  vars();
  expr_t z = expr_var("z");
  struct { expr_t t; const char *mode[3]; } cases[] = {
    {expr_mul(expr_add(x, y), z),
     {"((x+y)*z)", "((x+y)*z)", "((x+y)*z)"}},
    {expr_add(x, expr_mul(y, z)),
     {"(x+(y*z))", "(x+(y*z))", "(x+(y*z))"}},
    {expr_const(3.0),
     {"(3.000000e+00)", "(3)", "3.000000e+00"}},
    {expr_mul(x, expr_const(-2.0)),
     {"((-2.000000e+00)*x)", "((-2)*x)", "(-2.000000e+00*x)"}},
    {expr_neg(expr_apply_func(Sin, x)),
     {"(-(SIN(x)))", "(-(sin(x)))", "(-(sin(x)))"}},
    {expr_pow(x, expr_const(3.0)),
     {"(x**(3.000000e+00))", "(x*x*x)", "(x*x*x)"}},
    {expr_pow(x, expr_const(0.5)),
     {"(x**(5.000000e-01))", "(EXP((5.000000e-01)*LOG(x)))", "(pow(x,5.000000e-01))"}},
    {expr_pow(x, expr_const(-2.0)),
     {"(x**(-2.000000e+00))", "(EXP((-2)*LOG(x)))", "(pow(x,-2.000000e+00))"}},
    {expr_pow(x, y),
     {"(x**y)", "(EXP(y*LOG(x)))", "(pow(x,y))"}},
  };

  for (size_t i = 0; i < sizeof cases / sizeof *cases; i++)
    for (int m = 1; m <= 3; m++) {
      int failed = unit_failed;
      CHECK_STR(printed(cases[i].t, m), cases[i].mode[m - 1]);
      if (unit_failed > failed) printf("  in case %zu, mode %d\n", i, m);
    }
  expr_free_all();
}

TEST(function_names) {
  vars();
  /* In the order of expr_func_t. */
  static const char *fortran[] = {"EXP", "SIN", "COS", "TAN", "LOG", "LOG10",
    "COSH", "SINH", "TANH", "ASIN", "ACOS", "ATAN", "ACOSH", "ASINH", "ATANH"};
  static const char *c[] = {"exp", "sin", "cos", "tan", "log", "log10",
    "cosh", "sinh", "tanh", "asin", "acos", "atan", "acosh", "asinh", "atanh"};
  char want[16];

  for (int f = Exp; f <= Atanh; f++) {
    expr_t t = expr_apply_func((expr_func_t)f, x);
    int failed = unit_failed;
    snprintf(want, sizeof want, "%s(x)", fortran[f]);
    CHECK_STR(printed(t, 1), want);
    snprintf(want, sizeof want, "%s(x)", c[f]);
    CHECK_STR(printed(t, 2), want);
    CHECK_STR(printed(t, 3), want);
    if (unit_failed > failed) printf("  in %s\n", c[f]);
  }
  expr_free_all();
}

/* A long Fortran expression goes on continuation lines marked "     &".
   No line passes column 72, counting the caller's prefix on the first.
   expr_print returns the number of continuation lines. */
TEST(fortran_line_break) {
  enum { terms = 8, start = 18 }; /* start: "      gvar(1,1) = " */
  expr_t t = expr_var("x");
  char want[1024] = "";
  for (int i = 0; i < terms; i++) {
    t = expr_add(t, expr_mul(expr_const(2.0e6), expr_var("x")));
    strcat(want, "(");
  }
  strcat(want, "x");
  for (int i = 0; i < terms; i++)
    strcat(want, "+((2.000000e+06)*x))");

  char joined[1024];
  size_t n = 0;
  int col = start, breaks = 0;
  int counted = print_count(t, 1, start);
  for (const char *p = buf; *p; p++) {
    if (strncmp(p, "\n     &", 7) == 0) {
      breaks++;
      p += 6;
      col = 6;
    } else {
      joined[n++] = *p;
      col++;
      CHECK(col <= 72);
    }
  }
  joined[n] = '\0';
  CHECK(breaks >= 2);
  CHECK_INT(counted, breaks);
  CHECK_STR(joined, want);
  CHECK_INT(print_count(expr_var("x"), 1, start), 0);
  expr_free_all();
}

/* Operations share their arguments' subtrees and must not change them. */
TEST(arguments_unchanged) {
  vars();
  expr_t shared = expr_mul(expr_apply_func(Sin, x), y);
  char before[1024];
  snprintf(before, sizeof before, "%s", printed(shared, 3));

  expr_t sum = expr_add(shared, shared);
  expr_derive(sum, "x");
  expr_subst_var(sum, "x", 1.0);
  expr_subst_expr(sum, "y", shared);
  expr_neg(shared);

  CHECK_STR(printed(shared, 3), before);
  CHECK_DBL(expr_eval(expr_subst_var(expr_subst_var(shared, "x", 0.5), "y", 2.0)),
            2 * sin(0.5), TOL);
  CHECK_DBL(expr_eval(expr_subst_var(expr_subst_var(sum, "x", 0.5), "y", 2.0)),
            4 * sin(0.5), TOL);
  expr_free_all();
}

UNIT_MAIN(operators_evaluate, functions_evaluate_and_derive, operators_derive,
          error_status, substitution, simplification, printing, function_names,
          fortran_line_break, arguments_unchanged)

# Changes

## Unreleased

The 1990s sources have been modernized so kc builds cleanly with
current C compilers, and an automated test suite has been added.

### Build and tooling

* CMake replaces `kc-inst` and the per-platform Makefiles. Only a C
  compiler is needed.
* A hand-written lexer and recursive-descent parser (`src/parser.c`)
  replace the flex and bison sources, so building kc no longer needs
  flex and bison. The input language is unchanged.
* The sources build as C17 (or C23) without warnings under
  `-Wall -Wextra -Wpedantic` on current GCC and clang.
* `kci` runs kc in mode 3, compiles the model and runs the simulation
  in a temporary directory, so it no longer overwrites `model.c` and
  `model.h` in the current directory.
* C99 complex numbers replace the custom `Complex` type. `complex.h` is
  no longer installed.
* Floating-point contraction is disabled, so mode 1 results no longer
  depend on the compiler or CPU.
* Legacy material (retired generators, DOS copies, platform Makefiles,
  site-specific scripts) has been removed. It remains in git history.
* Expression trees are immutable and allocated from an arena: every
  operation returns a new tree that shares its arguments instead of
  copying them. This removes the memory leaks of the old copying API
  and shrinks `symbmath.c` by about 600 lines. The generated code is
  unchanged.
* The expression reducer looks only at each new node instead of
  reducing whole trees again at every level of derivatives and
  substitutions. The generated code is unchanged.
* Only `expr_eval` sets the error status that `expr_get_error` returns,
  and evaluating an empty tree now reports `EXPR_NO_EXPR` instead of a
  stale status. The generated code is unchanged.
* The expression API in `symbmath.h` has new names: the type `Tree` is
  now `expr_t`, the functions `TreeAdd`, `TreeEval`, ... are
  `expr_add`, `expr_eval`, ..., and the status codes are `EXPR_OK`,
  `EXPR_NO_EVAL` and `EXPR_NO_EXPR`. The generated code is unchanged.
* The CMake option `KC_SANITIZE` builds kc with AddressSanitizer and
  UndefinedBehaviorSanitizer.
* A small generic growable array (`src/array.h`) is available for
  tables whose size is not known in advance. `ARRAY(T)` declares one,
  `array_add` appends a zeroed element and `array_free` releases it.
* The table manager's tables, their counters and their entry types are
  private to `tableman.c`. Other files use them only through the
  functions in `tableman.h`, and `codegen.c` sizes its rate buffer by
  the number of reactions instead of the table capacities. The
  generated code is unchanged.
* kc frees the table manager's tables before it exits.

### Tests

* A golden-output test suite runs every example model in all five
  modes and compares all generated files, including the end state of
  mode 3 simulations. Models that kc must reject are tested too.
* GitHub Actions runs the suite on Linux (GCC, clang, C23) and macOS
  (clang, GCC 14).
  One more Linux job runs it with sanitizers. Its leak check also
  reports memory that only a global still points to at exit.
* New test models cover the derivatives of all functions
  (`derivatives1`, `derivatives2`) and second and third derivatives by
  dynamical variables in mode 5 (`hessian`).
* A new test model covers the rules of the expression reducer
  (`reduce1`).
* New test models cover syntax errors (`err-syntax`) and the
  consistency checks (`err-checks`).
* A small unit-test framework (`test/unit/unit.h`) tests single C
  modules directly. Each `test/unit/<module>_test.c` is registered with
  `kc_unit_test` and runs as the test `unit.<module>`.
* Unit tests of the expression trees (`unit.symbmath`) cover
  construction, evaluation, substitution, derivatives of every operator
  and function, the reduction rules and printing in all three
  languages.
* A new test model (`large`) exceeds every limit of the old fixed-size
  tables.

### Changed results

* kc reports every syntax error in a model, not only the first, and
  says what it expected. If a model has any error, kc exits with
  status 1 and generates no code; before, it generated code from the
  part of the model it had read and exited with status 0.
* kc checks models for consistency and reports these mistakes as
  errors: rate constants that do not fit the reaction (a backward rate
  on a one-way reaction, none on a two-way reaction, an equilibrium
  without `K`), anything defined twice, a species in `[ ]` that takes
  part in no reaction, an initial value for a variable without a
  differential equation, and a constant, initial value or `#parameter`
  field that uses a variable. Four example models had such mistakes and
  have been fixed; in `real.des`, two reactions numbered 101 had been
  merged into one.
* Numbers in a model are read in double precision instead of single
  precision, so mode 1 Jacobians and generated constants show the exact
  values written in the model.
* The initial values may be left out of a model; they default to 0.
* An equilibrium's `K = ...` ends with `;` like the other rate
  constants.
* Mode 4 warns on stderr when a Fortran statement needs more than the
  19 continuation lines that Fortran 77 allows, and names the
  statement. The statement is still written: gfortran accepts it by
  default, stricter compilers may not. `large.des` has three such
  statements.

* Mode 1 uses the intended default precision (`epsa` = 1.0e-18) when
  the model sets none. Before, the precision was 0: eight models
  reported a failure in `hqr2`, and D3 printed all-zero eigenvectors.
  The eigenvector output (mostly normalization and sign) changes for
  16 models.
* Reducing `f+(-g)` and `f-(-g)` kept the negation, so the sign of `g`
  flipped every time the expression was reduced. Single Jacobian
  entries of gtf and shn90 had the wrong value, which changes their
  mode 1 eigenvalues and mode 3 end states. In other models only the
  printed form changes, e.g. `x+(-(y))` is now `x-y`.
* Expressions are reduced further, so rate expressions and Jacobians
  are shorter: constants are folded through products (`(2*y)*3` is now
  `6*y`), signs and constant factors move out of products and
  quotients, `-1*f` becomes `-f`, negative constants and factors turn
  `+` into `-`, and constants are never `-0`. The generated C code of
  the test models is about 9% smaller. Regrouped floating-point
  operations change mode 3 end states by at most 2.2e-4 relative,
  apart from values that are numerically zero.

### Bug fixes

* Models larger than the fixed table sizes (150 reactions, 250 species
  and constants, 50 constraints or differential equations, 25
  parameters, print entries or string constants, 10 constants per
  species) were silently truncated, and could crash kc. The tables now
  grow as needed, so models are limited only by memory. Table lookups
  of unknown reactions no longer read past the end of the table.
* kc crashed with a segfault or "double free or corruption" on many
  models with glibc 2.43, because new expression tree nodes were not
  initialized.
* An unclosed comment made kc loop forever, and a comment ending in
  `**/` was not always recognized as closed.
* Line numbers in kc's messages were too low after multi-line
  comments.
* Names longer than 24 characters overflowed a buffer; they are now
  reported as an error.
* Mode 1: fixed out-of-bounds reads when normalizing eigenvectors and
  in the `hqr2` loop exit test (`m==1` instead of `m==l`), which made
  eigenvectors depend on heap contents.
* Mode 2: the generated `reac_F` is declared as returning `double`; it
  used to truncate its result to `int`.
* Mode 3: the species names of non-autonomous models were stored one
  slot too low. Generated simulators now compile as C17.
* Mode 5: the range check of preference values could never trigger.
* Mode 5: integral constants too large for an `int` (e.g. 4e11) were
  written as 2147483647 or -2147483648, depending on the CPU. They are
  now written in exponent notation.
* Several uninitialized variables have been fixed, including the
  result of `expr_eval` and table lookups of unknown names.
* The warning for an unknown command-line option printed the wrong
  character.
* Derivatives of functions: ln gave 0, tan and tanh gave `u'/(u*2)`,
  asinh gave `u'`, acosh was not implemented and acos crashed kc.
* `asinh`, `acosh` and `atanh` of constants evaluated to their
  argument.
* Mode 2: the initial values in `in.dat` were shifted by one species;
  the first one was read out of bounds.
* Mode 5: second and third derivatives by dynamical variables were
  stored in the wrong slot, which made kc crash on models with two
  parameters and a dynamical variable. The `djacobian` procedure
  assigned the wrong variables, with a division by zero in models
  without constraints.
* The code generators counted the dynamical variables as the number
  of species minus the number of constraints. A duplicated constraint,
  or one on a species in no reaction, made that count too low and
  overflowed a buffer. They now count the species that no constraint
  fixes. The parser already rejects such models, so the generated code
  is unchanged.
* Generated Fortran code printed no function name for `sinh`, `cosh`,
  `tanh`, `asin`, `acos` and `atan`, so `atan(x)` came out as `x)`.
* Generated C and Pascal code printed a power with a whole exponent
  below 1, such as `x^(-2)`, as just its base. It is now written as
  `pow(x,-2)` in C and `EXP((-2)*LOG(x))` in Pascal.
* Generated Fortran code could have lines longer than 72 columns, and
  Fortran ignores everything past column 72, so long expressions with
  constants lost their ends. Expressions now go on a continuation line
  before a token that would not fit. Line breaks in the generated C and
  Pascal code moved too; the code itself is unchanged.

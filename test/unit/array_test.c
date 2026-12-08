#include <limits.h>
#include <stdint.h>
#include <sys/wait.h>
#include <unistd.h>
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

/* Calls array_grow in a child process; true if it exits with status 1 after
   printing "kc: out of memory" on stderr. */
static int grow_exits_out_of_memory(int need, size_t size) {
  int fd[2];
  char out[64] = "";
  ssize_t len = 0, n;
  int status;

  if (pipe(fd) != 0) return 0;
  fflush(stdout);
  pid_t pid = fork();
  if (pid == 0) {
    int cap = 0;
    dup2(fd[1], STDERR_FILENO);
    array_grow(NULL, &cap, need, size);
    _exit(0);
  }
  close(fd[1]);
  while ((n = read(fd[0], out + len, sizeof out - 1 - len)) > 0) len += n;
  close(fd[0]);
  return pid > 0 && waitpid(pid, &status, 0) == pid && WIFEXITED(status)
         && WEXITSTATUS(status) == 1 && strcmp(out, "kc: out of memory\n") == 0;
}

TEST(overflow_exits) {
  CHECK(grow_exits_out_of_memory(INT_MAX, 1));          /* capacity overflows int */
  CHECK(grow_exits_out_of_memory(8, SIZE_MAX / 8 + 1)); /* 8 * size wraps to 0 */
}

UNIT_MAIN(grows_and_keeps_contents, new_slots_are_zero, overflow_exits)

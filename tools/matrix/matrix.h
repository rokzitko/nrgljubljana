#include <string>

#define NSYMS 200 /* maximum number of symbols */

struct symtab {
  char *name;
  double (*funcptr)(double);
  double value;
  bool defined; // a value was assigned
};

struct symtab *symlook(char *);

// Report an error at the current position of the input and exit with nonzero status.
[[noreturn]] void fail(const std::string &message);

bool next_file(); // open the next input file as yyin
void enter_file(const std::string &name);

struct vec {
  double val;
  struct vec *next;
};

struct mat {
  struct vec *vec;
  struct mat *next;
};

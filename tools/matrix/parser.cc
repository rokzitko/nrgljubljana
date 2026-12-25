/* A Bison parser, made by GNU Bison 3.8.2.  */

/* Bison implementation for Yacc-like parsers in C

   Copyright (C) 1984, 1989-1990, 2000-2015, 2018-2021 Free Software Foundation,
   Inc.

   This program is free software: you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   You should have received a copy of the GNU General Public License
   along with this program.  If not, see <https://www.gnu.org/licenses/>.  */

/* As a special exception, you may create a larger work that contains
   part or all of the Bison parser skeleton and distribute that work
   under terms of your choice, so long as that work isn't itself a
   parser generator using the skeleton or a modified version thereof
   as a parser skeleton.  Alternatively, if you modify or redistribute
   the parser skeleton itself, you may (at your option) remove this
   special exception, which will cause the skeleton and the resulting
   Bison output files to be licensed under the GNU General Public
   License without this special exception.

   This special exception was added by the Free Software Foundation in
   version 2.2 of Bison.  */

/* C LALR(1) parser skeleton written by Richard Stallman, by
   simplifying the original so-called "semantic" parser.  */

/* DO NOT RELY ON FEATURES THAT ARE NOT DOCUMENTED in the manual,
   especially those whose name start with YY_ or yy_.  They are
   private implementation details that can be changed or removed.  */

/* All symbols defined below should begin with yy or YY, to avoid
   infringing on user name space.  This should be done even for local
   variables, as they might otherwise be expanded by user macros.
   There are some unavoidable exceptions within include files to
   define necessary library symbols; they are noted "INFRINGES ON
   USER NAME SPACE" below.  */

/* Identify Bison output, and Bison version.  */
#define YYBISON 30802

/* Bison version string.  */
#define YYBISON_VERSION "3.8.2"

/* Skeleton name.  */
#define YYSKELETON_NAME "yacc.c"

/* Pure parsers.  */
#define YYPURE 0

/* Push parsers.  */
#define YYPUSH 0

/* Pull parsers.  */
#define YYPULL 1




/* First part of user prologue.  */
#line 7 "parser.yy"

#include <cstddef>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <ios>
#include <istream>
#include <ostream>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <cmath>
#include <unistd.h>
#include <string>
#include <vector>

#include "matrix.h"

using namespace std;

struct symtab symtab[NSYMS];

void dump_vector(struct vec *dvec);
void dump_matrix(struct mat *dmat);
void free_vector(struct vec *dvec);
void free_matrix(struct mat *dmat);
void clear_symtab();

// channel index - 0 based
// Wilson chain site index - 0 based
// V - 0 based (variables are V11, V12, etc.)

double gammapolch(int);
double coefxi(int, int);
double coefzeta(int, int);
double coefdelta(int, int);
double coefkappa(int, int);
double coefV(int, int); // Nambu indexes; channel index not implemented yet
double call(const struct symtab *, double);
void yyerror(const char *);
int yylex();

bool numberedch = false; // number suffix?
bool sc = false;
int nrchannels = 1;

ostream & OUT = cout;
string prefix = "";

bool verbose = false;
bool veryverbose = false;

#line 124 "parser.cc"

# ifndef YY_CAST
#  ifdef __cplusplus
#   define YY_CAST(Type, Val) static_cast<Type> (Val)
#   define YY_REINTERPRET_CAST(Type, Val) reinterpret_cast<Type> (Val)
#  else
#   define YY_CAST(Type, Val) ((Type) (Val))
#   define YY_REINTERPRET_CAST(Type, Val) ((Type) (Val))
#  endif
# endif
# ifndef YY_NULLPTR
#  if defined __cplusplus
#   if 201103L <= __cplusplus
#    define YY_NULLPTR nullptr
#   else
#    define YY_NULLPTR 0
#   endif
#  else
#   define YY_NULLPTR ((void*)0)
#  endif
# endif

#include "parser.hh"
/* Symbol kind.  */
enum yysymbol_kind_t
{
  YYSYMBOL_YYEMPTY = -2,
  YYSYMBOL_YYEOF = 0,                      /* "end of file"  */
  YYSYMBOL_YYerror = 1,                    /* error  */
  YYSYMBOL_YYUNDEF = 2,                    /* "invalid token"  */
  YYSYMBOL_STRING = 3,                     /* STRING  */
  YYSYMBOL_NAME = 4,                       /* NAME  */
  YYSYMBOL_NUMBER = 5,                     /* NUMBER  */
  YYSYMBOL_INTEGER = 6,                    /* INTEGER  */
  YYSYMBOL_7_ = 7,                         /* '-'  */
  YYSYMBOL_8_ = 8,                         /* '+'  */
  YYSYMBOL_9_ = 9,                         /* '*'  */
  YYSYMBOL_10_ = 10,                       /* '/'  */
  YYSYMBOL_11_ = 11,                       /* ','  */
  YYSYMBOL_UMINUS = 12,                    /* UMINUS  */
  YYSYMBOL_PARSE = 13,                     /* PARSE  */
  YYSYMBOL_EXIT = 14,                      /* EXIT  */
  YYSYMBOL_GAMMAPOLCH = 15,                /* GAMMAPOLCH  */
  YYSYMBOL_COEFZETA = 16,                  /* COEFZETA  */
  YYSYMBOL_COEFXI = 17,                    /* COEFXI  */
  YYSYMBOL_COEFDELTA = 18,                 /* COEFDELTA  */
  YYSYMBOL_COEFKAPPA = 19,                 /* COEFKAPPA  */
  YYSYMBOL_COEFV = 20,                     /* COEFV  */
  YYSYMBOL_21_n_ = 21,                     /* '\n'  */
  YYSYMBOL_22_ = 22,                       /* '='  */
  YYSYMBOL_23_ = 23,                       /* '('  */
  YYSYMBOL_24_ = 24,                       /* ')'  */
  YYSYMBOL_25_ = 25,                       /* '['  */
  YYSYMBOL_26_ = 26,                       /* ']'  */
  YYSYMBOL_27_ = 27,                       /* '{'  */
  YYSYMBOL_28_ = 28,                       /* '}'  */
  YYSYMBOL_YYACCEPT = 29,                  /* $accept  */
  YYSYMBOL_statement_list = 30,            /* statement_list  */
  YYSYMBOL_statement = 31,                 /* statement  */
  YYSYMBOL_expression = 32,                /* expression  */
  YYSYMBOL_expressionlist = 33,            /* expressionlist  */
  YYSYMBOL_vector = 34,                    /* vector  */
  YYSYMBOL_vectorlist = 35,                /* vectorlist  */
  YYSYMBOL_matrix = 36                     /* matrix  */
};
typedef enum yysymbol_kind_t yysymbol_kind_t;




#ifdef short
# undef short
#endif

/* On compilers that do not define __PTRDIFF_MAX__ etc., make sure
   <limits.h> and (if available) <stdint.h> are included
   so that the code can choose integer types of a good width.  */

#ifndef __PTRDIFF_MAX__
# include <limits.h> /* INFRINGES ON USER NAME SPACE */
# if defined __STDC_VERSION__ && 199901 <= __STDC_VERSION__
#  include <stdint.h> /* INFRINGES ON USER NAME SPACE */
#  define YY_STDINT_H
# endif
#endif

/* Narrow types that promote to a signed type and that can represent a
   signed or unsigned integer of at least N bits.  In tables they can
   save space and decrease cache pressure.  Promoting to a signed type
   helps avoid bugs in integer arithmetic.  */

#ifdef __INT_LEAST8_MAX__
typedef __INT_LEAST8_TYPE__ yytype_int8;
#elif defined YY_STDINT_H
typedef int_least8_t yytype_int8;
#else
typedef signed char yytype_int8;
#endif

#ifdef __INT_LEAST16_MAX__
typedef __INT_LEAST16_TYPE__ yytype_int16;
#elif defined YY_STDINT_H
typedef int_least16_t yytype_int16;
#else
typedef short yytype_int16;
#endif

/* Work around bug in HP-UX 11.23, which defines these macros
   incorrectly for preprocessor constants.  This workaround can likely
   be removed in 2023, as HPE has promised support for HP-UX 11.23
   (aka HP-UX 11i v2) only through the end of 2022; see Table 2 of
   <https://h20195.www2.hpe.com/V2/getpdf.aspx/4AA4-7673ENW.pdf>.  */
#ifdef __hpux
# undef UINT_LEAST8_MAX
# undef UINT_LEAST16_MAX
# define UINT_LEAST8_MAX 255
# define UINT_LEAST16_MAX 65535
#endif

#if defined __UINT_LEAST8_MAX__ && __UINT_LEAST8_MAX__ <= __INT_MAX__
typedef __UINT_LEAST8_TYPE__ yytype_uint8;
#elif (!defined __UINT_LEAST8_MAX__ && defined YY_STDINT_H \
       && UINT_LEAST8_MAX <= INT_MAX)
typedef uint_least8_t yytype_uint8;
#elif !defined __UINT_LEAST8_MAX__ && UCHAR_MAX <= INT_MAX
typedef unsigned char yytype_uint8;
#else
typedef short yytype_uint8;
#endif

#if defined __UINT_LEAST16_MAX__ && __UINT_LEAST16_MAX__ <= __INT_MAX__
typedef __UINT_LEAST16_TYPE__ yytype_uint16;
#elif (!defined __UINT_LEAST16_MAX__ && defined YY_STDINT_H \
       && UINT_LEAST16_MAX <= INT_MAX)
typedef uint_least16_t yytype_uint16;
#elif !defined __UINT_LEAST16_MAX__ && USHRT_MAX <= INT_MAX
typedef unsigned short yytype_uint16;
#else
typedef int yytype_uint16;
#endif

#ifndef YYPTRDIFF_T
# if defined __PTRDIFF_TYPE__ && defined __PTRDIFF_MAX__
#  define YYPTRDIFF_T __PTRDIFF_TYPE__
#  define YYPTRDIFF_MAXIMUM __PTRDIFF_MAX__
# elif defined PTRDIFF_MAX
#  ifndef ptrdiff_t
#   include <stddef.h> /* INFRINGES ON USER NAME SPACE */
#  endif
#  define YYPTRDIFF_T ptrdiff_t
#  define YYPTRDIFF_MAXIMUM PTRDIFF_MAX
# else
#  define YYPTRDIFF_T long
#  define YYPTRDIFF_MAXIMUM LONG_MAX
# endif
#endif

#ifndef YYSIZE_T
# ifdef __SIZE_TYPE__
#  define YYSIZE_T __SIZE_TYPE__
# elif defined size_t
#  define YYSIZE_T size_t
# elif defined __STDC_VERSION__ && 199901 <= __STDC_VERSION__
#  include <stddef.h> /* INFRINGES ON USER NAME SPACE */
#  define YYSIZE_T size_t
# else
#  define YYSIZE_T unsigned
# endif
#endif

#define YYSIZE_MAXIMUM                                  \
  YY_CAST (YYPTRDIFF_T,                                 \
           (YYPTRDIFF_MAXIMUM < YY_CAST (YYSIZE_T, -1)  \
            ? YYPTRDIFF_MAXIMUM                         \
            : YY_CAST (YYSIZE_T, -1)))

#define YYSIZEOF(X) YY_CAST (YYPTRDIFF_T, sizeof (X))


/* Stored state numbers (used for stacks). */
typedef yytype_int8 yy_state_t;

/* State numbers in computations.  */
typedef int yy_state_fast_t;

#ifndef YY_
# if defined YYENABLE_NLS && YYENABLE_NLS
#  if ENABLE_NLS
#   include <libintl.h> /* INFRINGES ON USER NAME SPACE */
#   define YY_(Msgid) dgettext ("bison-runtime", Msgid)
#  endif
# endif
# ifndef YY_
#  define YY_(Msgid) Msgid
# endif
#endif


#ifndef YY_ATTRIBUTE_PURE
# if defined __GNUC__ && 2 < __GNUC__ + (96 <= __GNUC_MINOR__)
#  define YY_ATTRIBUTE_PURE __attribute__ ((__pure__))
# else
#  define YY_ATTRIBUTE_PURE
# endif
#endif

#ifndef YY_ATTRIBUTE_UNUSED
# if defined __GNUC__ && 2 < __GNUC__ + (7 <= __GNUC_MINOR__)
#  define YY_ATTRIBUTE_UNUSED __attribute__ ((__unused__))
# else
#  define YY_ATTRIBUTE_UNUSED
# endif
#endif

/* Suppress unused-variable warnings by "using" E.  */
#if ! defined lint || defined __GNUC__
# define YY_USE(E) ((void) (E))
#else
# define YY_USE(E) /* empty */
#endif

/* Suppress an incorrect diagnostic about yylval being uninitialized.  */
#if defined __GNUC__ && ! defined __ICC && 406 <= __GNUC__ * 100 + __GNUC_MINOR__
# if __GNUC__ * 100 + __GNUC_MINOR__ < 407
#  define YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN                           \
    _Pragma ("GCC diagnostic push")                                     \
    _Pragma ("GCC diagnostic ignored \"-Wuninitialized\"")
# else
#  define YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN                           \
    _Pragma ("GCC diagnostic push")                                     \
    _Pragma ("GCC diagnostic ignored \"-Wuninitialized\"")              \
    _Pragma ("GCC diagnostic ignored \"-Wmaybe-uninitialized\"")
# endif
# define YY_IGNORE_MAYBE_UNINITIALIZED_END      \
    _Pragma ("GCC diagnostic pop")
#else
# define YY_INITIAL_VALUE(Value) Value
#endif
#ifndef YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
# define YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
# define YY_IGNORE_MAYBE_UNINITIALIZED_END
#endif
#ifndef YY_INITIAL_VALUE
# define YY_INITIAL_VALUE(Value) /* Nothing. */
#endif

#if defined __cplusplus && defined __GNUC__ && ! defined __ICC && 6 <= __GNUC__
# define YY_IGNORE_USELESS_CAST_BEGIN                          \
    _Pragma ("GCC diagnostic push")                            \
    _Pragma ("GCC diagnostic ignored \"-Wuseless-cast\"")
# define YY_IGNORE_USELESS_CAST_END            \
    _Pragma ("GCC diagnostic pop")
#endif
#ifndef YY_IGNORE_USELESS_CAST_BEGIN
# define YY_IGNORE_USELESS_CAST_BEGIN
# define YY_IGNORE_USELESS_CAST_END
#endif


#define YY_ASSERT(E) ((void) (0 && (E)))

#if !defined yyoverflow

/* The parser invokes alloca or malloc; define the necessary symbols.  */

# ifdef YYSTACK_USE_ALLOCA
#  if YYSTACK_USE_ALLOCA
#   ifdef __GNUC__
#    define YYSTACK_ALLOC __builtin_alloca
#   elif defined __BUILTIN_VA_ARG_INCR
#    include <alloca.h> /* INFRINGES ON USER NAME SPACE */
#   elif defined _AIX
#    define YYSTACK_ALLOC __alloca
#   elif defined _MSC_VER
#    include <malloc.h> /* INFRINGES ON USER NAME SPACE */
#    define alloca _alloca
#   else
#    define YYSTACK_ALLOC alloca
#    if ! defined _ALLOCA_H && ! defined EXIT_SUCCESS
#     include <stdlib.h> /* INFRINGES ON USER NAME SPACE */
      /* Use EXIT_SUCCESS as a witness for stdlib.h.  */
#     ifndef EXIT_SUCCESS
#      define EXIT_SUCCESS 0
#     endif
#    endif
#   endif
#  endif
# endif

# ifdef YYSTACK_ALLOC
   /* Pacify GCC's 'empty if-body' warning.  */
#  define YYSTACK_FREE(Ptr) do { /* empty */; } while (0)
#  ifndef YYSTACK_ALLOC_MAXIMUM
    /* The OS might guarantee only one guard page at the bottom of the stack,
       and a page size can be as small as 4096 bytes.  So we cannot safely
       invoke alloca (N) if N exceeds 4096.  Use a slightly smaller number
       to allow for a few compiler-allocated temporary stack slots.  */
#   define YYSTACK_ALLOC_MAXIMUM 4032 /* reasonable circa 2006 */
#  endif
# else
#  define YYSTACK_ALLOC YYMALLOC
#  define YYSTACK_FREE YYFREE
#  ifndef YYSTACK_ALLOC_MAXIMUM
#   define YYSTACK_ALLOC_MAXIMUM YYSIZE_MAXIMUM
#  endif
#  if (defined __cplusplus && ! defined EXIT_SUCCESS \
       && ! ((defined YYMALLOC || defined malloc) \
             && (defined YYFREE || defined free)))
#   include <stdlib.h> /* INFRINGES ON USER NAME SPACE */
#   ifndef EXIT_SUCCESS
#    define EXIT_SUCCESS 0
#   endif
#  endif
#  ifndef YYMALLOC
#   define YYMALLOC malloc
#   if ! defined malloc && ! defined EXIT_SUCCESS
void *malloc (YYSIZE_T); /* INFRINGES ON USER NAME SPACE */
#   endif
#  endif
#  ifndef YYFREE
#   define YYFREE free
#   if ! defined free && ! defined EXIT_SUCCESS
void free (void *); /* INFRINGES ON USER NAME SPACE */
#   endif
#  endif
# endif
#endif /* !defined yyoverflow */

#if (! defined yyoverflow \
     && (! defined __cplusplus \
         || (defined YYSTYPE_IS_TRIVIAL && YYSTYPE_IS_TRIVIAL)))

/* A type that is properly aligned for any stack member.  */
union yyalloc
{
  yy_state_t yyss_alloc;
  YYSTYPE yyvs_alloc;
};

/* The size of the maximum gap between one aligned stack and the next.  */
# define YYSTACK_GAP_MAXIMUM (YYSIZEOF (union yyalloc) - 1)

/* The size of an array large to enough to hold all stacks, each with
   N elements.  */
# define YYSTACK_BYTES(N) \
     ((N) * (YYSIZEOF (yy_state_t) + YYSIZEOF (YYSTYPE)) \
      + YYSTACK_GAP_MAXIMUM)

# define YYCOPY_NEEDED 1

/* Relocate STACK from its old location to the new one.  The
   local variables YYSIZE and YYSTACKSIZE give the old and new number of
   elements in the stack, and YYPTR gives the new location of the
   stack.  Advance YYPTR to a properly aligned location for the next
   stack.  */
# define YYSTACK_RELOCATE(Stack_alloc, Stack)                           \
    do                                                                  \
      {                                                                 \
        YYPTRDIFF_T yynewbytes;                                         \
        YYCOPY (&yyptr->Stack_alloc, Stack, yysize);                    \
        Stack = &yyptr->Stack_alloc;                                    \
        yynewbytes = yystacksize * YYSIZEOF (*Stack) + YYSTACK_GAP_MAXIMUM; \
        yyptr += yynewbytes / YYSIZEOF (*yyptr);                        \
      }                                                                 \
    while (0)

#endif

#if defined YYCOPY_NEEDED && YYCOPY_NEEDED
/* Copy COUNT objects from SRC to DST.  The source and destination do
   not overlap.  */
# ifndef YYCOPY
#  if defined __GNUC__ && 1 < __GNUC__
#   define YYCOPY(Dst, Src, Count) \
      __builtin_memcpy (Dst, Src, YY_CAST (YYSIZE_T, (Count)) * sizeof (*(Src)))
#  else
#   define YYCOPY(Dst, Src, Count)              \
      do                                        \
        {                                       \
          YYPTRDIFF_T yyi;                      \
          for (yyi = 0; yyi < (Count); yyi++)   \
            (Dst)[yyi] = (Src)[yyi];            \
        }                                       \
      while (0)
#  endif
# endif
#endif /* !YYCOPY_NEEDED */

/* YYFINAL -- State number of the termination state.  */
#define YYFINAL  37
/* YYLAST -- Last index in YYTABLE.  */
#define YYLAST   158

/* YYNTOKENS -- Number of terminals.  */
#define YYNTOKENS  29
/* YYNNTS -- Number of nonterminals.  */
#define YYNNTS  8
/* YYNRULES -- Number of rules.  */
#define YYNRULES  34
/* YYNSTATES -- Number of states.  */
#define YYNSTATES  86

/* YYMAXUTOK -- Last valid token kind.  */
#define YYMAXUTOK   270


/* YYTRANSLATE(TOKEN-NUM) -- Symbol number corresponding to TOKEN-NUM
   as returned by yylex, with out-of-bounds checking.  */
#define YYTRANSLATE(YYX)                                \
  (0 <= (YYX) && (YYX) <= YYMAXUTOK                     \
   ? YY_CAST (yysymbol_kind_t, yytranslate[YYX])        \
   : YYSYMBOL_YYUNDEF)

/* YYTRANSLATE[TOKEN-NUM] -- Symbol number corresponding to TOKEN-NUM
   as returned by yylex.  */
static const yytype_int8 yytranslate[] =
{
       0,     2,     2,     2,     2,     2,     2,     2,     2,     2,
      21,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
      23,    24,     9,     8,    11,     7,     2,    10,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,    22,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,    25,     2,    26,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,    27,     2,    28,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     1,     2,     3,     4,
       5,     6,    12,    13,    14,    15,    16,    17,    18,    19,
      20
};

#if YYDEBUG
/* YYRLINE[YYN] -- Source line where rule number YYN was defined.  */
static const yytype_uint8 yyrline[] =
{
       0,    86,    86,    87,    90,    97,    98,    99,   100,   104,
     107,   108,   109,   110,   114,   115,   116,   117,   118,   122,
     123,   126,   127,   128,   129,   130,   131,   134,   139,   147,
     148,   151,   156,   164,   165
};
#endif

/** Accessing symbol of state STATE.  */
#define YY_ACCESSING_SYMBOL(State) YY_CAST (yysymbol_kind_t, yystos[State])

#if YYDEBUG || 0
/* The user-facing name of the symbol whose (internal) number is
   YYSYMBOL.  No bounds checking.  */
static const char *yysymbol_name (yysymbol_kind_t yysymbol) YY_ATTRIBUTE_UNUSED;

/* YYTNAME[SYMBOL-NUM] -- String name of the symbol SYMBOL-NUM.
   First, the terminals, then, starting at YYNTOKENS, nonterminals.  */
static const char *const yytname[] =
{
  "\"end of file\"", "error", "\"invalid token\"", "STRING", "NAME",
  "NUMBER", "INTEGER", "'-'", "'+'", "'*'", "'/'", "','", "UMINUS",
  "PARSE", "EXIT", "GAMMAPOLCH", "COEFZETA", "COEFXI", "COEFDELTA",
  "COEFKAPPA", "COEFV", "'\\n'", "'='", "'('", "')'", "'['", "']'", "'{'",
  "'}'", "$accept", "statement_list", "statement", "expression",
  "expressionlist", "vector", "vectorlist", "matrix", YY_NULLPTR
};

static const char *
yysymbol_name (yysymbol_kind_t yysymbol)
{
  return yytname[yysymbol];
}
#endif

#define YYPACT_NINF (-19)

#define yypact_value_is_default(Yyn) \
  ((Yyn) == YYPACT_NINF)

#define YYTABLE_NINF (-1)

#define yytable_value_is_error(Yyn) \
  0

/* YYPACT[STATE-NUM] -- Index in YYTABLE of the portion describing
   STATE-NUM.  */
static const yytype_int16 yypact[] =
{
     110,    15,   -19,   -19,   134,   -19,   -18,   -11,   -10,    17,
      32,    33,   134,    45,    16,    20,    92,   -19,   -19,   134,
     134,   134,   -17,   -19,    53,    60,    61,    63,    65,    77,
      -6,    70,   -19,    71,    56,    80,    64,   -19,    82,   -19,
     134,   134,   134,   134,    92,    46,     3,    78,   100,   101,
     108,   109,   111,   -19,    93,   134,   -19,    96,   -19,   -19,
      18,    18,   -19,   -19,   -19,   -19,   -19,   125,   126,   128,
     129,   130,   -19,   -19,    90,   -19,   116,   117,   118,   119,
     120,   -19,   -19,   -19,   -19,   -19
};

/* YYDEFACT[STATE-NUM] -- Default reduction number in state STATE-NUM.
   Performed when YYTABLE does not specify something else to do.  Zero
   means the default is an error.  */
static const yytype_int8 yydefact[] =
{
       9,    18,    16,    17,     0,     8,     0,     0,     0,     0,
       0,     0,     0,     0,     9,     0,     5,     6,     7,     0,
       0,     0,    18,    14,     0,     0,     0,     0,     0,     0,
       0,     0,    29,    27,     0,    31,     0,     1,     0,     2,
       0,     0,     0,     0,     4,     0,     0,     0,     0,     0,
       0,     0,     0,    15,    29,     0,    30,     0,    34,     3,
      11,    10,    12,    13,    19,    20,    21,     0,     0,     0,
       0,     0,    33,    28,     0,    32,     0,     0,     0,     0,
       0,    23,    22,    24,    25,    26
};

/* YYPGOTO[NTERM-NUM].  */
static const yytype_int16 yypgoto[] =
{
     -19,   -19,   133,     5,   103,   -13,    91,   -19
};

/* YYDEFGOTO[NTERM-NUM].  */
static const yytype_int8 yydefgoto[] =
{
       0,    14,    15,    33,    34,    17,    36,    18
};

/* YYTABLE[YYPACT[STATE-NUM]] -- What to do in state STATE-NUM.  If
   positive, shift that token.  If negative, reduce the rule whose
   number is the opposite.  If YYTABLE_NINF, syntax error.  */
static const yytype_int8 yytable[] =
{
      35,    40,    41,    42,    43,    16,    20,    24,    21,    23,
      40,    41,    42,    43,    25,    26,    37,    30,    53,    16,
       1,     2,     3,     4,    44,    45,    46,    42,    43,    65,
       5,     6,     7,     8,     9,    10,    11,    19,    20,    12,
      21,    39,    27,    13,    35,    60,    61,    62,    63,    22,
       2,     3,     4,    40,    41,    42,    43,    28,    29,    47,
       6,     7,     8,     9,    10,    11,    48,    49,    12,    50,
      64,    51,    31,    32,    22,     2,     3,     4,    40,    41,
      42,    43,    55,    52,    56,     6,     7,     8,     9,    10,
      11,    57,    58,    12,    22,     2,     3,     4,    54,    40,
      41,    42,    43,    59,    66,     6,     7,     8,     9,    10,
      11,    67,    68,    12,     1,     2,     3,     4,    32,    69,
      70,    72,    71,    74,     5,     6,     7,     8,     9,    10,
      11,    76,    77,    12,    78,    79,    80,    13,    22,     2,
       3,     4,    81,    82,    83,    84,    85,    38,    75,     6,
       7,     8,     9,    10,    11,     0,     0,    12,    73
};

static const yytype_int8 yycheck[] =
{
      13,     7,     8,     9,    10,     0,    23,    25,    25,     4,
       7,     8,     9,    10,    25,    25,     0,    12,    24,    14,
       4,     5,     6,     7,    19,    20,    21,     9,    10,    26,
      14,    15,    16,    17,    18,    19,    20,    22,    23,    23,
      25,    21,    25,    27,    57,    40,    41,    42,    43,     4,
       5,     6,     7,     7,     8,     9,    10,    25,    25,     6,
      15,    16,    17,    18,    19,    20,     6,     6,    23,     6,
      24,     6,    27,    28,     4,     5,     6,     7,     7,     8,
       9,    10,    11,     6,    28,    15,    16,    17,    18,    19,
      20,    11,    28,    23,     4,     5,     6,     7,    28,     7,
       8,     9,    10,    21,    26,    15,    16,    17,    18,    19,
      20,    11,    11,    23,     4,     5,     6,     7,    28,    11,
      11,    28,    11,    27,    14,    15,    16,    17,    18,    19,
      20,     6,     6,    23,     6,     6,     6,    27,     4,     5,
       6,     7,    26,    26,    26,    26,    26,    14,    57,    15,
      16,    17,    18,    19,    20,    -1,    -1,    23,    55
};

/* YYSTOS[STATE-NUM] -- The symbol kind of the accessing symbol of
   state STATE-NUM.  */
static const yytype_int8 yystos[] =
{
       0,     4,     5,     6,     7,    14,    15,    16,    17,    18,
      19,    20,    23,    27,    30,    31,    32,    34,    36,    22,
      23,    25,     4,    32,    25,    25,    25,    25,    25,    25,
      32,    27,    28,    32,    33,    34,    35,     0,    31,    21,
       7,     8,     9,    10,    32,    32,    32,     6,     6,     6,
       6,     6,     6,    24,    28,    11,    28,    11,    28,    21,
      32,    32,    32,    32,    24,    26,    26,    11,    11,    11,
      11,    11,    28,    33,    27,    35,     6,     6,     6,     6,
       6,    26,    26,    26,    26,    26
};

/* YYR1[RULE-NUM] -- Symbol kind of the left-hand side of rule RULE-NUM.  */
static const yytype_int8 yyr1[] =
{
       0,    29,    30,    30,    31,    31,    31,    31,    31,    31,
      32,    32,    32,    32,    32,    32,    32,    32,    32,    32,
      32,    32,    32,    32,    32,    32,    32,    33,    33,    34,
      34,    35,    35,    36,    36
};

/* YYR2[RULE-NUM] -- Number of symbols on the right-hand side of rule RULE-NUM.  */
static const yytype_int8 yyr2[] =
{
       0,     2,     2,     3,     3,     1,     1,     1,     1,     0,
       3,     3,     3,     3,     2,     3,     1,     1,     1,     4,
       4,     4,     6,     6,     6,     6,     6,     1,     3,     2,
       3,     1,     3,     4,     3
};


enum { YYENOMEM = -2 };

#define yyerrok         (yyerrstatus = 0)
#define yyclearin       (yychar = YYEMPTY)

#define YYACCEPT        goto yyacceptlab
#define YYABORT         goto yyabortlab
#define YYERROR         goto yyerrorlab
#define YYNOMEM         goto yyexhaustedlab


#define YYRECOVERING()  (!!yyerrstatus)

#define YYBACKUP(Token, Value)                                    \
  do                                                              \
    if (yychar == YYEMPTY)                                        \
      {                                                           \
        yychar = (Token);                                         \
        yylval = (Value);                                         \
        YYPOPSTACK (yylen);                                       \
        yystate = *yyssp;                                         \
        goto yybackup;                                            \
      }                                                           \
    else                                                          \
      {                                                           \
        yyerror (YY_("syntax error: cannot back up")); \
        YYERROR;                                                  \
      }                                                           \
  while (0)

/* Backward compatibility with an undocumented macro.
   Use YYerror or YYUNDEF. */
#define YYERRCODE YYUNDEF


/* Enable debugging if requested.  */
#if YYDEBUG

# ifndef YYFPRINTF
#  include <stdio.h> /* INFRINGES ON USER NAME SPACE */
#  define YYFPRINTF fprintf
# endif

# define YYDPRINTF(Args)                        \
do {                                            \
  if (yydebug)                                  \
    YYFPRINTF Args;                             \
} while (0)




# define YY_SYMBOL_PRINT(Title, Kind, Value, Location)                    \
do {                                                                      \
  if (yydebug)                                                            \
    {                                                                     \
      YYFPRINTF (stderr, "%s ", Title);                                   \
      yy_symbol_print (stderr,                                            \
                  Kind, Value); \
      YYFPRINTF (stderr, "\n");                                           \
    }                                                                     \
} while (0)


/*-----------------------------------.
| Print this symbol's value on YYO.  |
`-----------------------------------*/

static void
yy_symbol_value_print (FILE *yyo,
                       yysymbol_kind_t yykind, YYSTYPE const * const yyvaluep)
{
  FILE *yyoutput = yyo;
  YY_USE (yyoutput);
  if (!yyvaluep)
    return;
  YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
  YY_USE (yykind);
  YY_IGNORE_MAYBE_UNINITIALIZED_END
}


/*---------------------------.
| Print this symbol on YYO.  |
`---------------------------*/

static void
yy_symbol_print (FILE *yyo,
                 yysymbol_kind_t yykind, YYSTYPE const * const yyvaluep)
{
  YYFPRINTF (yyo, "%s %s (",
             yykind < YYNTOKENS ? "token" : "nterm", yysymbol_name (yykind));

  yy_symbol_value_print (yyo, yykind, yyvaluep);
  YYFPRINTF (yyo, ")");
}

/*------------------------------------------------------------------.
| yy_stack_print -- Print the state stack from its BOTTOM up to its |
| TOP (included).                                                   |
`------------------------------------------------------------------*/

static void
yy_stack_print (yy_state_t *yybottom, yy_state_t *yytop)
{
  YYFPRINTF (stderr, "Stack now");
  for (; yybottom <= yytop; yybottom++)
    {
      int yybot = *yybottom;
      YYFPRINTF (stderr, " %d", yybot);
    }
  YYFPRINTF (stderr, "\n");
}

# define YY_STACK_PRINT(Bottom, Top)                            \
do {                                                            \
  if (yydebug)                                                  \
    yy_stack_print ((Bottom), (Top));                           \
} while (0)


/*------------------------------------------------.
| Report that the YYRULE is going to be reduced.  |
`------------------------------------------------*/

static void
yy_reduce_print (yy_state_t *yyssp, YYSTYPE *yyvsp,
                 int yyrule)
{
  int yylno = yyrline[yyrule];
  int yynrhs = yyr2[yyrule];
  int yyi;
  YYFPRINTF (stderr, "Reducing stack by rule %d (line %d):\n",
             yyrule - 1, yylno);
  /* The symbols being reduced.  */
  for (yyi = 0; yyi < yynrhs; yyi++)
    {
      YYFPRINTF (stderr, "   $%d = ", yyi + 1);
      yy_symbol_print (stderr,
                       YY_ACCESSING_SYMBOL (+yyssp[yyi + 1 - yynrhs]),
                       &yyvsp[(yyi + 1) - (yynrhs)]);
      YYFPRINTF (stderr, "\n");
    }
}

# define YY_REDUCE_PRINT(Rule)          \
do {                                    \
  if (yydebug)                          \
    yy_reduce_print (yyssp, yyvsp, Rule); \
} while (0)

/* Nonzero means print parse trace.  It is left uninitialized so that
   multiple parsers can coexist.  */
int yydebug;
#else /* !YYDEBUG */
# define YYDPRINTF(Args) ((void) 0)
# define YY_SYMBOL_PRINT(Title, Kind, Value, Location)
# define YY_STACK_PRINT(Bottom, Top)
# define YY_REDUCE_PRINT(Rule)
#endif /* !YYDEBUG */


/* YYINITDEPTH -- initial size of the parser's stacks.  */
#ifndef YYINITDEPTH
# define YYINITDEPTH 200
#endif

/* YYMAXDEPTH -- maximum size the stacks can grow to (effective only
   if the built-in stack extension method is used).

   Do not make this value too large; the results are undefined if
   YYSTACK_ALLOC_MAXIMUM < YYSTACK_BYTES (YYMAXDEPTH)
   evaluated with infinite-precision integer arithmetic.  */

#ifndef YYMAXDEPTH
# define YYMAXDEPTH 10000
#endif






/*-----------------------------------------------.
| Release the memory associated to this symbol.  |
`-----------------------------------------------*/

static void
yydestruct (const char *yymsg,
            yysymbol_kind_t yykind, YYSTYPE *yyvaluep)
{
  YY_USE (yyvaluep);
  if (!yymsg)
    yymsg = "Deleting";
  YY_SYMBOL_PRINT (yymsg, yykind, yyvaluep, yylocationp);

  YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
  YY_USE (yykind);
  YY_IGNORE_MAYBE_UNINITIALIZED_END
}


/* Lookahead token kind.  */
int yychar;

/* The semantic value of the lookahead symbol.  */
YYSTYPE yylval;
/* Number of syntax errors so far.  */
int yynerrs;




/*----------.
| yyparse.  |
`----------*/

int
yyparse (void)
{
    yy_state_fast_t yystate = 0;
    /* Number of tokens to shift before error messages enabled.  */
    int yyerrstatus = 0;

    /* Refer to the stacks through separate pointers, to allow yyoverflow
       to reallocate them elsewhere.  */

    /* Their size.  */
    YYPTRDIFF_T yystacksize = YYINITDEPTH;

    /* The state stack: array, bottom, top.  */
    yy_state_t yyssa[YYINITDEPTH];
    yy_state_t *yyss = yyssa;
    yy_state_t *yyssp = yyss;

    /* The semantic value stack: array, bottom, top.  */
    YYSTYPE yyvsa[YYINITDEPTH];
    YYSTYPE *yyvs = yyvsa;
    YYSTYPE *yyvsp = yyvs;

  int yyn;
  /* The return value of yyparse.  */
  int yyresult;
  /* Lookahead symbol kind.  */
  yysymbol_kind_t yytoken = YYSYMBOL_YYEMPTY;
  /* The variables used to return semantic value and location from the
     action routines.  */
  YYSTYPE yyval;



#define YYPOPSTACK(N)   (yyvsp -= (N), yyssp -= (N))

  /* The number of symbols on the RHS of the reduced rule.
     Keep to zero when no symbol should be popped.  */
  int yylen = 0;

  YYDPRINTF ((stderr, "Starting parse\n"));

  yychar = YYEMPTY; /* Cause a token to be read.  */

  goto yysetstate;


/*------------------------------------------------------------.
| yynewstate -- push a new state, which is found in yystate.  |
`------------------------------------------------------------*/
yynewstate:
  /* In all cases, when you get here, the value and location stacks
     have just been pushed.  So pushing a state here evens the stacks.  */
  yyssp++;


/*--------------------------------------------------------------------.
| yysetstate -- set current state (the top of the stack) to yystate.  |
`--------------------------------------------------------------------*/
yysetstate:
  YYDPRINTF ((stderr, "Entering state %d\n", yystate));
  YY_ASSERT (0 <= yystate && yystate < YYNSTATES);
  YY_IGNORE_USELESS_CAST_BEGIN
  *yyssp = YY_CAST (yy_state_t, yystate);
  YY_IGNORE_USELESS_CAST_END
  YY_STACK_PRINT (yyss, yyssp);

  if (yyss + yystacksize - 1 <= yyssp)
#if !defined yyoverflow && !defined YYSTACK_RELOCATE
    YYNOMEM;
#else
    {
      /* Get the current used size of the three stacks, in elements.  */
      YYPTRDIFF_T yysize = yyssp - yyss + 1;

# if defined yyoverflow
      {
        /* Give user a chance to reallocate the stack.  Use copies of
           these so that the &'s don't force the real ones into
           memory.  */
        yy_state_t *yyss1 = yyss;
        YYSTYPE *yyvs1 = yyvs;

        /* Each stack pointer address is followed by the size of the
           data in use in that stack, in bytes.  This used to be a
           conditional around just the two extra args, but that might
           be undefined if yyoverflow is a macro.  */
        yyoverflow (YY_("memory exhausted"),
                    &yyss1, yysize * YYSIZEOF (*yyssp),
                    &yyvs1, yysize * YYSIZEOF (*yyvsp),
                    &yystacksize);
        yyss = yyss1;
        yyvs = yyvs1;
      }
# else /* defined YYSTACK_RELOCATE */
      /* Extend the stack our own way.  */
      if (YYMAXDEPTH <= yystacksize)
        YYNOMEM;
      yystacksize *= 2;
      if (YYMAXDEPTH < yystacksize)
        yystacksize = YYMAXDEPTH;

      {
        yy_state_t *yyss1 = yyss;
        union yyalloc *yyptr =
          YY_CAST (union yyalloc *,
                   YYSTACK_ALLOC (YY_CAST (YYSIZE_T, YYSTACK_BYTES (yystacksize))));
        if (! yyptr)
          YYNOMEM;
        YYSTACK_RELOCATE (yyss_alloc, yyss);
        YYSTACK_RELOCATE (yyvs_alloc, yyvs);
#  undef YYSTACK_RELOCATE
        if (yyss1 != yyssa)
          YYSTACK_FREE (yyss1);
      }
# endif

      yyssp = yyss + yysize - 1;
      yyvsp = yyvs + yysize - 1;

      YY_IGNORE_USELESS_CAST_BEGIN
      YYDPRINTF ((stderr, "Stack size increased to %ld\n",
                  YY_CAST (long, yystacksize)));
      YY_IGNORE_USELESS_CAST_END

      if (yyss + yystacksize - 1 <= yyssp)
        YYABORT;
    }
#endif /* !defined yyoverflow && !defined YYSTACK_RELOCATE */


  if (yystate == YYFINAL)
    YYACCEPT;

  goto yybackup;


/*-----------.
| yybackup.  |
`-----------*/
yybackup:
  /* Do appropriate processing given the current state.  Read a
     lookahead token if we need one and don't already have one.  */

  /* First try to decide what to do without reference to lookahead token.  */
  yyn = yypact[yystate];
  if (yypact_value_is_default (yyn))
    goto yydefault;

  /* Not known => get a lookahead token if don't already have one.  */

  /* YYCHAR is either empty, or end-of-input, or a valid lookahead.  */
  if (yychar == YYEMPTY)
    {
      YYDPRINTF ((stderr, "Reading a token\n"));
      yychar = yylex ();
    }

  if (yychar <= YYEOF)
    {
      yychar = YYEOF;
      yytoken = YYSYMBOL_YYEOF;
      YYDPRINTF ((stderr, "Now at end of input.\n"));
    }
  else if (yychar == YYerror)
    {
      /* The scanner already issued an error message, process directly
         to error recovery.  But do not keep the error token as
         lookahead, it is too special and may lead us to an endless
         loop in error recovery. */
      yychar = YYUNDEF;
      yytoken = YYSYMBOL_YYerror;
      goto yyerrlab1;
    }
  else
    {
      yytoken = YYTRANSLATE (yychar);
      YY_SYMBOL_PRINT ("Next token is", yytoken, &yylval, &yylloc);
    }

  /* If the proper action on seeing token YYTOKEN is to reduce or to
     detect an error, take that action.  */
  yyn += yytoken;
  if (yyn < 0 || YYLAST < yyn || yycheck[yyn] != yytoken)
    goto yydefault;
  yyn = yytable[yyn];
  if (yyn <= 0)
    {
      if (yytable_value_is_error (yyn))
        goto yyerrlab;
      yyn = -yyn;
      goto yyreduce;
    }

  /* Count tokens shifted since error; after three, turn off error
     status.  */
  if (yyerrstatus)
    yyerrstatus--;

  /* Shift the lookahead token.  */
  YY_SYMBOL_PRINT ("Shifting", yytoken, &yylval, &yylloc);
  yystate = yyn;
  YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
  *++yyvsp = yylval;
  YY_IGNORE_MAYBE_UNINITIALIZED_END

  /* Discard the shifted token.  */
  yychar = YYEMPTY;
  goto yynewstate;


/*-----------------------------------------------------------.
| yydefault -- do the default action for the current state.  |
`-----------------------------------------------------------*/
yydefault:
  yyn = yydefact[yystate];
  if (yyn == 0)
    goto yyerrlab;
  goto yyreduce;


/*-----------------------------.
| yyreduce -- do a reduction.  |
`-----------------------------*/
yyreduce:
  /* yyn is the number of a rule to reduce with.  */
  yylen = yyr2[yyn];

  /* If YYLEN is nonzero, implement the default value of the action:
     '$$ = $1'.

     Otherwise, the following line sets YYVAL to garbage.
     This behavior is undocumented and Bison
     users should not rely upon it.  Assigning to YYVAL
     unconditionally makes the parser a bit smaller, and it avoids a
     GCC warning that YYVAL may be used uninitialized.  */
  yyval = yyvsp[1-yylen];


  YY_REDUCE_PRINT (yyn);
  switch (yyn)
    {
  case 4: /* statement: NAME '=' expression  */
#line 90 "parser.yy"
                                        {
                   if (veryverbose) {
		     cerr << "Defining " << (yyvsp[-2].symp)->name << "=" << (yyvsp[0].dval) << endl;
		   }
                   (yyvsp[-2].symp)->value = (yyvsp[0].dval); 
                   (yyvsp[-2].symp)->defined = true;
		}
#line 1208 "parser.cc"
    break;

  case 5: /* statement: expression  */
#line 97 "parser.yy"
                                        { OUT << prefix << (yyvsp[0].dval) << endl; }
#line 1214 "parser.cc"
    break;

  case 6: /* statement: vector  */
#line 98 "parser.yy"
                                        { OUT << prefix; dump_vector((yyvsp[0].dvec)); free_vector((yyvsp[0].dvec)); }
#line 1220 "parser.cc"
    break;

  case 7: /* statement: matrix  */
#line 99 "parser.yy"
                                        { OUT << prefix; dump_matrix((yyvsp[0].dmat)); free_matrix((yyvsp[0].dmat)); }
#line 1226 "parser.cc"
    break;

  case 8: /* statement: EXIT  */
#line 100 "parser.yy"
                     {
	           /* We are done! */
		   exit(1);
		}
#line 1235 "parser.cc"
    break;

  case 10: /* expression: expression '+' expression  */
#line 107 "parser.yy"
                                          { (yyval.dval) = (yyvsp[-2].dval) + (yyvsp[0].dval); }
#line 1241 "parser.cc"
    break;

  case 11: /* expression: expression '-' expression  */
#line 108 "parser.yy"
                                          { (yyval.dval) = (yyvsp[-2].dval) - (yyvsp[0].dval); }
#line 1247 "parser.cc"
    break;

  case 12: /* expression: expression '*' expression  */
#line 109 "parser.yy"
                                          { (yyval.dval) = (yyvsp[-2].dval) * (yyvsp[0].dval); }
#line 1253 "parser.cc"
    break;

  case 13: /* expression: expression '/' expression  */
#line 111 "parser.yy"
                                {	if((yyvsp[0].dval) == 0.0) fail("divide by zero");
					(yyval.dval) = (yyvsp[-2].dval) / (yyvsp[0].dval);
				}
#line 1261 "parser.cc"
    break;

  case 14: /* expression: '-' expression  */
#line 114 "parser.yy"
                                                { (yyval.dval) = -(yyvsp[0].dval); }
#line 1267 "parser.cc"
    break;

  case 15: /* expression: '(' expression ')'  */
#line 115 "parser.yy"
                                        { (yyval.dval) = (yyvsp[-1].dval); }
#line 1273 "parser.cc"
    break;

  case 17: /* expression: INTEGER  */
#line 117 "parser.yy"
                                        { (yyval.dval) = (yyvsp[0].ival); }
#line 1279 "parser.cc"
    break;

  case 18: /* expression: NAME  */
#line 118 "parser.yy"
                                        {
			if(!(yyvsp[0].symp)->defined) fail(string((yyvsp[0].symp)->name) + ((yyvsp[0].symp)->funcptr ? " needs an argument" : " is not defined"));
			(yyval.dval) = (yyvsp[0].symp)->value;
		}
#line 1288 "parser.cc"
    break;

  case 19: /* expression: NAME '(' expression ')'  */
#line 122 "parser.yy"
                                        { (yyval.dval) = call((yyvsp[-3].symp), (yyvsp[-1].dval)); }
#line 1294 "parser.cc"
    break;

  case 20: /* expression: NAME '[' expression ']'  */
#line 123 "parser.yy"
                                        { (yyval.dval) = call((yyvsp[-3].symp), (yyvsp[-1].dval)); }
#line 1300 "parser.cc"
    break;

  case 21: /* expression: GAMMAPOLCH '[' INTEGER ']'  */
#line 126 "parser.yy"
                                         { (yyval.dval) = gammapolch((yyvsp[-1].ival)); }
#line 1306 "parser.cc"
    break;

  case 22: /* expression: COEFXI '[' INTEGER ',' INTEGER ']'  */
#line 127 "parser.yy"
                                                     { (yyval.dval) = coefxi((yyvsp[-3].ival), (yyvsp[-1].ival)); }
#line 1312 "parser.cc"
    break;

  case 23: /* expression: COEFZETA '[' INTEGER ',' INTEGER ']'  */
#line 128 "parser.yy"
                                                           { (yyval.dval) = coefzeta((yyvsp[-3].ival), (yyvsp[-1].ival)); }
#line 1318 "parser.cc"
    break;

  case 24: /* expression: COEFDELTA '[' INTEGER ',' INTEGER ']'  */
#line 129 "parser.yy"
                                                         { (yyval.dval) = coefdelta((yyvsp[-3].ival), (yyvsp[-1].ival)); }
#line 1324 "parser.cc"
    break;

  case 25: /* expression: COEFKAPPA '[' INTEGER ',' INTEGER ']'  */
#line 130 "parser.yy"
                                                         { (yyval.dval) = coefkappa((yyvsp[-3].ival), (yyvsp[-1].ival)); }
#line 1330 "parser.cc"
    break;

  case 26: /* expression: COEFV '[' INTEGER ',' INTEGER ']'  */
#line 131 "parser.yy"
                                                           { (yyval.dval) = coefV((yyvsp[-3].ival), (yyvsp[-1].ival)); }
#line 1336 "parser.cc"
    break;

  case 27: /* expressionlist: expression  */
#line 134 "parser.yy"
                            {
                (yyval.dvec) = new(struct vec);
		(yyval.dvec)->val = (yyvsp[0].dval);
    		(yyval.dvec)->next = 0;
            }
#line 1346 "parser.cc"
    break;

  case 28: /* expressionlist: expression ',' expressionlist  */
#line 139 "parser.yy"
                                  {
                struct vec *new_node = new(struct vec);
		new_node->val = (yyvsp[-2].dval);
		new_node->next = (yyvsp[0].dvec);
		(yyval.dvec) = new_node;
	    }
#line 1357 "parser.cc"
    break;

  case 29: /* vector: '{' '}'  */
#line 147 "parser.yy"
                   { (yyval.dvec) = 0; }
#line 1363 "parser.cc"
    break;

  case 30: /* vector: '{' expressionlist '}'  */
#line 148 "parser.yy"
                           { (yyval.dvec) = (yyvsp[-1].dvec); }
#line 1369 "parser.cc"
    break;

  case 31: /* vectorlist: vector  */
#line 151 "parser.yy"
                   {
               (yyval.dmat) = new(struct mat);
	       (yyval.dmat)->vec = (yyvsp[0].dvec);
	       (yyval.dmat)->next = 0;
         }
#line 1379 "parser.cc"
    break;

  case 32: /* vectorlist: vector ',' vectorlist  */
#line 156 "parser.yy"
                          {
                struct mat *new_node = new(struct mat);
		new_node->vec = (yyvsp[-2].dvec);
		new_node->next = (yyvsp[0].dmat);
		(yyval.dmat) = new_node;
	 }
#line 1390 "parser.cc"
    break;

  case 33: /* matrix: '{' '{' '}' '}'  */
#line 164 "parser.yy"
                        { (yyval.dmat) = 0; }
#line 1396 "parser.cc"
    break;

  case 34: /* matrix: '{' vectorlist '}'  */
#line 165 "parser.yy"
                       { (yyval.dmat) = (yyvsp[-1].dmat); }
#line 1402 "parser.cc"
    break;


#line 1406 "parser.cc"

      default: break;
    }
  /* User semantic actions sometimes alter yychar, and that requires
     that yytoken be updated with the new translation.  We take the
     approach of translating immediately before every use of yytoken.
     One alternative is translating here after every semantic action,
     but that translation would be missed if the semantic action invokes
     YYABORT, YYACCEPT, or YYERROR immediately after altering yychar or
     if it invokes YYBACKUP.  In the case of YYABORT or YYACCEPT, an
     incorrect destructor might then be invoked immediately.  In the
     case of YYERROR or YYBACKUP, subsequent parser actions might lead
     to an incorrect destructor call or verbose syntax error message
     before the lookahead is translated.  */
  YY_SYMBOL_PRINT ("-> $$ =", YY_CAST (yysymbol_kind_t, yyr1[yyn]), &yyval, &yyloc);

  YYPOPSTACK (yylen);
  yylen = 0;

  *++yyvsp = yyval;

  /* Now 'shift' the result of the reduction.  Determine what state
     that goes to, based on the state we popped back to and the rule
     number reduced by.  */
  {
    const int yylhs = yyr1[yyn] - YYNTOKENS;
    const int yyi = yypgoto[yylhs] + *yyssp;
    yystate = (0 <= yyi && yyi <= YYLAST && yycheck[yyi] == *yyssp
               ? yytable[yyi]
               : yydefgoto[yylhs]);
  }

  goto yynewstate;


/*--------------------------------------.
| yyerrlab -- here on detecting error.  |
`--------------------------------------*/
yyerrlab:
  /* Make sure we have latest lookahead translation.  See comments at
     user semantic actions for why this is necessary.  */
  yytoken = yychar == YYEMPTY ? YYSYMBOL_YYEMPTY : YYTRANSLATE (yychar);
  /* If not already recovering from an error, report this error.  */
  if (!yyerrstatus)
    {
      ++yynerrs;
      yyerror (YY_("syntax error"));
    }

  if (yyerrstatus == 3)
    {
      /* If just tried and failed to reuse lookahead token after an
         error, discard it.  */

      if (yychar <= YYEOF)
        {
          /* Return failure if at end of input.  */
          if (yychar == YYEOF)
            YYABORT;
        }
      else
        {
          yydestruct ("Error: discarding",
                      yytoken, &yylval);
          yychar = YYEMPTY;
        }
    }

  /* Else will try to reuse lookahead token after shifting the error
     token.  */
  goto yyerrlab1;


/*---------------------------------------------------.
| yyerrorlab -- error raised explicitly by YYERROR.  |
`---------------------------------------------------*/
yyerrorlab:
  /* Pacify compilers when the user code never invokes YYERROR and the
     label yyerrorlab therefore never appears in user code.  */
  if (0)
    YYERROR;
  ++yynerrs;

  /* Do not reclaim the symbols of the rule whose action triggered
     this YYERROR.  */
  YYPOPSTACK (yylen);
  yylen = 0;
  YY_STACK_PRINT (yyss, yyssp);
  yystate = *yyssp;
  goto yyerrlab1;


/*-------------------------------------------------------------.
| yyerrlab1 -- common code for both syntax error and YYERROR.  |
`-------------------------------------------------------------*/
yyerrlab1:
  yyerrstatus = 3;      /* Each real token shifted decrements this.  */

  /* Pop stack until we find a state that shifts the error token.  */
  for (;;)
    {
      yyn = yypact[yystate];
      if (!yypact_value_is_default (yyn))
        {
          yyn += YYSYMBOL_YYerror;
          if (0 <= yyn && yyn <= YYLAST && yycheck[yyn] == YYSYMBOL_YYerror)
            {
              yyn = yytable[yyn];
              if (0 < yyn)
                break;
            }
        }

      /* Pop the current state because it cannot handle the error token.  */
      if (yyssp == yyss)
        YYABORT;


      yydestruct ("Error: popping",
                  YY_ACCESSING_SYMBOL (yystate), yyvsp);
      YYPOPSTACK (1);
      yystate = *yyssp;
      YY_STACK_PRINT (yyss, yyssp);
    }

  YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
  *++yyvsp = yylval;
  YY_IGNORE_MAYBE_UNINITIALIZED_END


  /* Shift the error token.  */
  YY_SYMBOL_PRINT ("Shifting", YY_ACCESSING_SYMBOL (yyn), yyvsp, yylsp);

  yystate = yyn;
  goto yynewstate;


/*-------------------------------------.
| yyacceptlab -- YYACCEPT comes here.  |
`-------------------------------------*/
yyacceptlab:
  yyresult = 0;
  goto yyreturnlab;


/*-----------------------------------.
| yyabortlab -- YYABORT comes here.  |
`-----------------------------------*/
yyabortlab:
  yyresult = 1;
  goto yyreturnlab;


/*-----------------------------------------------------------.
| yyexhaustedlab -- YYNOMEM (memory exhaustion) comes here.  |
`-----------------------------------------------------------*/
yyexhaustedlab:
  yyerror (YY_("memory exhausted"));
  yyresult = 2;
  goto yyreturnlab;


/*----------------------------------------------------------.
| yyreturnlab -- parsing is finished, clean up and return.  |
`----------------------------------------------------------*/
yyreturnlab:
  if (yychar != YYEMPTY)
    {
      /* Make sure we have latest lookahead translation.  See comments at
         user semantic actions for why this is necessary.  */
      yytoken = YYTRANSLATE (yychar);
      yydestruct ("Cleanup: discarding lookahead",
                  yytoken, &yylval);
    }
  /* Do not reclaim the symbols of the rule whose action triggered
     this YYABORT or YYACCEPT.  */
  YYPOPSTACK (yylen);
  YY_STACK_PRINT (yyss, yyssp);
  while (yyssp != yyss)
    {
      yydestruct ("Cleanup: popping",
                  YY_ACCESSING_SYMBOL (+*yyssp), yyvsp);
      YYPOPSTACK (1);
    }
#ifndef yyoverflow
  if (yyss != yyssa)
    YYSTACK_FREE (yyss);
#endif

  return yyresult;
}

#line 168 "parser.yy"

#include <getopt.h>
#include <common/version.hpp>

#include "../common/diagnostics.hpp"

/* look up a symbol table entry, add if not present */
struct symtab * symlook(char *s)
{
	struct symtab *sp;
	
	for(sp = symtab; sp < &symtab[NSYMS]; sp++) {
		/* is it already here? */
		if(sp->name && !strcmp(sp->name, s))
			return sp;
		
		/* is it free */
		if(!sp->name) {
			sp->name = strdup(s);
			return sp;
		}
		/* otherwise continue to next */
	}
	fail("too many symbols");
} /* symlook */

double call(const struct symtab *function, double x)
{
   if (!function->funcptr) fail(string(function->name) + " is not a function");
   return function->funcptr(x);
}

void addfunc(const char *name, double (*func)(double))
{
   struct symtab *sp = symlook(const_cast<char *>(name));
   sp->funcptr = func;
}

void usage()
{
  std::cout << "Usage: matrix [options] <file1> <file2> ...\n"
            << "  -h, --help     show this help\n"
            << "  -v             show resolved configuration and verbose diagnostics on standard error\n"
            << "  -vv            also show detailed parser diagnostics\n"
            << "  -V, --version  show project version\n"
            << "  -c channels    use numbered coefficient files for this many channels\n"
            << "  -s             accepted for compatibility; every coefficient file that exists is now read\n"
            << "  -p | -P        omit or add '= ' to output lines" << std::endl;
}

void parse_param(int argc, char *argv[])
{
  static const option long_options[] = {
    {"help", no_argument, nullptr, 'h'},
    {nullptr, 0, nullptr, 0}
  };
  int c;
  while ((c = getopt_long(argc, argv, "hc:vpPs", long_options, nullptr)) != -1) {
  switch (c) {
    case 'h':
      usage();
      exit(EXIT_SUCCESS);
  
    case 'v':
       if (verbose) veryverbose = true;
       verbose = true;
       break;
  
    case 'c':
       nrchannels = atoi(optarg);
       numberedch = true;
       break;
	
    case 's': // accepted for compatibility: the tables are now loaded by what is on disk, not by this switch
      sc = true;
      break;
  
      case 'p':
        prefix = "";
	break;
	
      case 'P':
        prefix = "= ";
	break;
	
      default:
        abort();
    }
  }
}

vector<double> theta;
vector<vector<double>> xi;
vector<vector<double>> zeta;
vector<vector<double>> delta;
vector<vector<double>> kappa;
vector<vector<vector<double>>> V;

// Which optional tables were found, per channel. xi and zeta are not here: every consumer reads them, so a missing
// one is an error while loading. The rest are required only where an expression uses them, which is what lets a
// template that has no pairing terms run without scdelta and sckappa, and one that reads coefV run without theta.
vector<char> has_theta;
vector<char> has_delta;
vector<char> has_kappa;
vector<char> has_V;

string coeffile(const string &name, int ch)
{
  return name + (numberedch ? to_string(ch) : "") + ".dat";
}

// The table an expression asks for must have been loaded. Called from the accessors rather than from the loader, so
// that the message names both the file and the symbol that wanted it.
void require_table(bool loaded, const string &filename, const char *symbol)
{
  if (!loaded) {
    cerr << "matrix: " << filename << " is needed by " << symbol << " but was not found." << endl;
    exit(1);
  }
}

bool load_vector(string filename, vector<double> &v)
{
  ifstream F(filename);
  if (!F) return false;
  while (F.good()) {
    double x;
    F >> x;
    if (!F.fail()) {
      v.push_back(x);
      if (verbose) {
        cerr << filename << " " << x << endl;
      }
    }
  }
  F.close();
  return true;
}

bool load_scalar(string filename, double &value)
{
  ifstream F(filename);
  if (!F) return false;
  F >> value;
  if (F.fail()) {
    cerr << "Can't read a number from " << filename << "." << endl;
    exit(1);
  }
  F.close();
  if (verbose) {
    cerr << filename << " " << value << endl;
  }
  return true;
}

void load_required_vector(string filename, vector<double> &v)
{
  if (!load_vector(filename, v)) {
    cerr << "Can't open " << filename << " for reading." << endl;
    exit(1);
  }
}

// Every coefficient table of every channel, whichever of them exist. Which ones a run needs depends on the
// expressions it evaluates, not on a command line switch: a template with no Z block reads coefV and no pairing
// tables, while a superconducting one reads scdelta and sckappa as well.
void load_discretization()
{
  for (int ch = 1; ch <= nrchannels ; ch++) {
    if (verbose)
      cerr << "Channel " << ch << endl;
    const string suffix = (numberedch ? to_string(ch) : "") + ".dat";

    load_required_vector("xi" + suffix, xi[ch-1]);
    load_required_vector("zeta" + suffix, zeta[ch-1]);

    has_theta[ch-1] = load_scalar("theta" + suffix, theta[ch-1]);
    if (has_theta[ch-1] && !(theta[ch-1] >= 0)) {
      cerr << "matrix: theta" << suffix << " must not be negative." << endl;
      exit(1);
    }

    has_delta[ch-1] = load_vector("scdelta" + suffix, delta[ch-1]);
    has_kappa[ch-1] = load_vector("sckappa" + suffix, kappa[ch-1]);

    // The Nambu structure is all four elements or none of them: a partial set is a staging mistake rather than a
    // run that does not need V.
    V[ch-1].resize(2);
    int found = 0;
    for (int i = 1; i <= 2; i++) {
      V[ch-1][i-1].resize(2);
      for (int j = 1; j <= 2; j++)
        if (load_scalar('V' + to_string(i) + to_string(j) + suffix, V[ch-1][i-1][j-1])) found++;
    }
    if (found != 0 && found != 4) {
      cerr << "matrix: channel " << ch << " has " << found << " of the four V{i}{j}" << suffix
           << " files; write all of them or none." << endl;
      exit(1);
    }
    has_V[ch-1] = (found == 4);
  }
}

// Global variables with filenames
char **filelist;
int remaining;
int current = 0;
FILE *file;
extern FILE *yyin;

extern "C" int yywrap(void) { return 1; } // the rule for the end of a file switches to the next one

bool next_file()
{
    if (current == remaining) return false; // we're done! The scanner may still read from the last file.

    if (file) {
      fclose(file);
      file = nullptr;
    }

    char *filename = filelist[current];
    
    if (verbose) {
      cerr << "Parsing " << filename << endl;
    }
    file = fopen(filename, "r");
    if (!file) {
      cerr << "Can't open " << filename << " for reading." << endl;
      exit(1);
    }
    yyin = file;
    enter_file(filename);
    current++;
    return true;
}

void report_configuration()
{
  if (!verbose) return;
  NRG::Tools::ConfigurationReport report("matrix");
  report.value("verbosity", veryverbose ? 2 : 1);
  // -s no longer selects which tables are read; it is reported only so that a caller passing it sees that it was seen.
  report.value("superconducting_switch", sc);
  report.value("channels", nrchannels);
  report.value("numbered_coefficient_files", numberedch);
  report.value("output.prefix", prefix.empty() ? "none" : "equals");
  report.value("output.precision", 18);
  report.resolved("input.mode", remaining == 0 ? "stdin" : "files", "positional arguments");
  report.value("input.count", remaining);
  if (remaining == 0) {
    report.resolved("input.0", "<stdin>", "no input files");
  } else {
    for (int i = 0; i < remaining; ++i) report.value("input." + to_string(i + 1), filelist[i]);
  }

  for (int ch = 1; ch <= nrchannels; ++ch) {
    const auto base = "channel." + to_string(ch) + ".";
    const auto suffix = (numberedch ? to_string(ch) : "") + ".dat";
    report.value(base + "xi.file", "xi" + suffix);
    report.value(base + "xi.count", xi[ch - 1].size());
    if (!xi[ch - 1].empty()) report.resolved(base + "xi.max_index", xi[ch - 1].size() - 1, "loaded coefficient file");
    report.value(base + "zeta.file", "zeta" + suffix);
    report.value(base + "zeta.count", zeta[ch - 1].size());
    if (!zeta[ch - 1].empty()) report.resolved(base + "zeta.max_index", zeta[ch - 1].size() - 1, "loaded coefficient file");
    // Each optional table is reported as it was found, so the report says what this run has to work with.
    report.value(base + "theta.file", "theta" + suffix);
    if (has_theta[ch - 1])
      report.value(base + "theta", theta[ch - 1]);
    else
      report.value(base + "theta", "not found");
    report.value(base + "delta.file", "scdelta" + suffix);
    report.value(base + "delta.count", has_delta[ch - 1] ? to_string(delta[ch - 1].size()) : "not found");
    report.value(base + "kappa.file", "sckappa" + suffix);
    report.value(base + "kappa.count", has_kappa[ch - 1] ? to_string(kappa[ch - 1].size()) : "not found");
    for (int i = 1; i <= 2; ++i)
      for (int j = 1; j <= 2; ++j) {
        const auto name = base + "V" + to_string(i) + to_string(j);
        report.value(name + ".file", "V" + to_string(i) + to_string(j) + suffix);
        if (has_V[ch - 1])
          report.value(name, V[ch - 1][i - 1][j - 1]);
        else
          report.value(name, "not found");
      }
  }
  report.write(cerr);
}

int main(int argc, char *argv[])
{
 if (NRG::Tools::report_version_if_requested(argc, argv, "matrix")) return EXIT_SUCCESS;
 cout << setprecision(18);

 parse_param(argc, argv);
 remaining = argc-optind; // arguments left = filenames!
 filelist = argv+optind; // copy the pointer
 
 theta.resize(nrchannels);
 zeta.resize(nrchannels);
 xi.resize(nrchannels);
 delta.resize(nrchannels);
 kappa.resize(nrchannels);
 V.resize(nrchannels);
 has_theta.assign(nrchannels, 0);
 has_delta.assign(nrchannels, 0);
 has_kappa.assign(nrchannels, 0);
 has_V.assign(nrchannels, 0);

 load_discretization();

 report_configuration();

 addfunc((const char *)"Sqrt", sqrt);
 addfunc((const char *)"sqrt", sqrt);
 addfunc((const char *)"exp", exp);
 addfunc((const char *)"log", log);

 if (remaining != 0) {
   // Read from files!
   next_file();
 }

 if (yyparse() != 0) return EXIT_FAILURE;

 if (verbose) {
  cerr << "DONE!" << endl;
 }

  clear_symtab();

 return 0;
}

void dump_vector(struct vec *dvec)
{
  struct vec *ptr = dvec;
  
  while (ptr) {
    OUT << ptr->val << (ptr->next != 0 ? " " : "");
    ptr = ptr->next;
  }
  OUT << endl;
}

void dump_matrix(struct mat *dmat)
{
  struct mat *ptr = dmat;
  
  while (ptr) {
    dump_vector(ptr->vec);
    if (ptr->next != 0) { 
      OUT << prefix;
    }
    ptr = ptr->next;
  }
}

void free_vector(struct vec *dvec)
{
  while (dvec) {
    auto *next = dvec->next;
    delete dvec;
    dvec = next;
  }
}

void free_matrix(struct mat *dmat)
{
  while (dmat) {
    free_vector(dmat->vec);
    auto *next = dmat->next;
    delete dmat;
    dmat = next;
  }
}

void clear_symtab()
{
  for (auto &entry : symtab) {
    free(entry.name);
    entry.name = nullptr;
    entry.funcptr = nullptr;
    entry.value = 0.0;
  }
}

struct vec * duplicate_vector(struct vec *dvec)
{
  struct vec *ptr = dvec;
  struct vec *head = 0;
  struct vec *previous = 0;
  
  while (ptr) {
    struct vec *new_node = new(struct vec);
    if (!head) {
      head = new_node;
    }
    if (previous) {
      previous->next = new_node;
    }
    previous = new_node;
    new_node->val = ptr->val;
    new_node->next = 0;

    ptr = ptr->next;
  }
  
  return head;
}

void check_channel(const char *name, int ch)
{
  if (ch < 1 || ch > nrchannels) fail(string(name) + ": channel " + to_string(ch) + " is not in 1.." + to_string(nrchannels));
}

double gammapolch(int ch)
{
  // In initial.m, gammaPolCh[] is defined as sqrt(theta/pi * Gamma) !!
  check_channel("gammaPolCh", ch);
  require_table(has_theta[ch-1], coeffile("theta", ch), "gammaPolCh");
  return sqrt(theta[ch-1]/M_PI);
}

// channel nr. has offset 1, i is 0 based
double coefficient(const char *name, const vector<vector<double>> &table, int ch, int i)
{
  check_channel(name, ch);
  if (i >= int(table[ch-1].size()))
    fail(string(name) + "[" + to_string(ch) + "," + to_string(i) + "]: the table has " + to_string(table[ch-1].size()) + " coefficients");
  return table[ch-1][i];
}

double coefzeta(int ch, int i)
{
  return coefficient("coefzeta", zeta, ch, i);
}

double coefxi(int ch, int i)
{
  return coefficient("coefxi", xi, ch, i);
}

double coefdelta(int ch, int i)
{
  check_channel("coefdelta", ch);
  require_table(has_delta[ch-1], coeffile("scdelta", ch), "coefdelta");
  return coefficient("coefdelta", delta, ch, i);
}

double coefkappa(int ch, int i)
{
  check_channel("coefkappa", ch);
  require_table(has_kappa[ch-1], coeffile("sckappa", ch), "coefkappa");
  return coefficient("coefkappa", kappa, ch, i);
}

// channel number has offset 1
// i,j have offset 1 (unlike in zeta/xi/... which are 0 based)
double coefV(int i, int j)
{
  const int ch = 1;
  require_table(has_V[ch-1], coeffile("V11", ch), "coefV");
  if (i < 1 || i > 2 || j < 1 || j > 2) fail("coefV[" + to_string(i) + "," + to_string(j) + "]: the indices are 1 or 2");
  return V[ch-1][i-1][j-1];
}

void yyerror(const char *error)
{
  fail(error);
}

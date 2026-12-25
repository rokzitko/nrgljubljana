%{
#include <cstdio>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <ostream>
#include <string>
#include <vector>

#include "parser.hh"
#include "matrix.h"
#include <cmath>

using namespace std;

extern bool verbose;
extern bool veryverbose;

typedef struct yy_buffer_state *YY_BUFFER_STATE;
extern FILE *yyin;

extern "C" int yywrap(void);

void parse_file(const char *);

int count_braces = 0;
int include_depth = 0;

// Position for error messages. A line break belongs to the line that it ends.
string file_name = "<stdin>";
int line_number = 1;
bool line_ended = false;
#define YY_USER_ACTION { if (line_ended) line_number++; line_ended = yytext[0] == '\n'; }

struct include_position {
  string file_name;
  int line_number;
};
vector<include_position> include_stack;

%}

%x incl
%x sys

ALPHANAME ([A-Za-z][_A-Za-z0-9]*)
TEXT ([A-Za-z][^\n]*)

%%
^#[^\n]*  ; /* Ignore comment lines */

gammaPolCh { return GAMMAPOLCH; }
coefxi     { return COEFXI; }
coefzeta   { return COEFZETA; }
coefdelta  { return COEFDELTA; }
coefkappa  { return COEFKAPPA; }
coefV      { return COEFV; }
parse      { BEGIN(incl); }

<incl>[ \t]* ;
<incl>[^ \t\n]+ {
	 parse_file(yytext);
	 BEGIN(INITIAL);
       }

^! { BEGIN(sys); }

<sys>[ \t]* ;
<sys>[^ \t\n]+ {
         [[maybe_unused]] const int command_status = system(yytext); // A ! command does not set the parser's exit status.
         BEGIN(INITIAL);
       }

[0-9]+ { 
         yylval.ival = atoi(yytext);
	 return INTEGER;
       }

([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)? {
		yylval.dval = atof(yytext);
		return NUMBER;
	}


[ \t]	;		 /* ignore white space */

^[ \t]*\[{ALPHANAME}\] ;    /* ignore sections (param); elsewhere [name] is the argument of a function */

{ALPHANAME}[ \t]*=[ \t]*/\n ; /* ignore parameters without a value */

{ALPHANAME}[ \t]*=[ \t]*{TEXT} { 
                     if (veryverbose) {
                       cerr << yytext << endl;
		     } 
		}

{ALPHANAME}	{	/* return symbol pointer */
		struct symtab *sp = symlook(yytext);

		yylval.symp = sp;
		return NAME;
	}

<<EOF>> {
           if (verbose) {
             cerr << "EOF" << endl;
	   }
	   if (count_braces > 0) fail("missing } at the end of the file");
	   // A line break ends the last statement of each file.
	   if (include_depth > 0) {
	     FILE *finished = yyin;
	     include_depth--;
	     yypop_buffer_state();
	     fclose(finished);
	     file_name = include_stack.back().file_name;
	     line_number = include_stack.back().line_number;
	     include_stack.pop_back();
	     return '\n';
	   }
	   if (next_file()) {
	     yyrestart(yyin);
	     return '\n';
	   }
	   static bool finished = false;
	   if (!finished) {
	     finished = true;
	     return '\n';
	   }
	   yyterminate();
	}

"$"	{ return 0; }

"{"     { count_braces++;
          return yytext[0];
	}
	
"}"     { if (count_braces == 0) fail("} without {");
          count_braces--;
          return yytext[0];
	}

\n	{
          if (count_braces > 0) {
	    // ignore line breaks when lists span multiple lines
	  } else {
	    return yytext[0];
	  }
	}
.	return yytext[0];
%%

// The following function is specific to flex lexer.
// (Called from parser, see matrix.y *)
void parse_file(const char *filename)
{
   printf("parsing \"%s\"\n", filename);
   FILE *F = fopen(filename, "r");
   if (!F) fail(string("can't open ") + filename + " for reading");
   YY_BUFFER_STATE buffer = yy_new_buffer(F, YY_BUF_SIZE);
   if (!buffer) fail("yy_new_buffer() failed");
   include_depth++;
   include_stack.push_back({file_name, line_number});
   enter_file(filename);
   yypush_buffer_state(buffer);
}

void enter_file(const string &name)
{
   file_name = name;
   line_number = 1;
   line_ended = false;
}

void fail(const string &message)
{
   cout.flush(); // keep the order of the results and the message
   cerr << "matrix: " << file_name << ":" << line_number << ": " << message << endl;
   exit(1);
}

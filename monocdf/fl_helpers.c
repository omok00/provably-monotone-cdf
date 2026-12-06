/* Binary64 primitives exported to the Python checker.  They are compiled with
   the same flags as the generated C++ (-fno-fast-math -ffp-contract=off), so
   the checker's concrete endpoint and junction evaluations use the operations
   the generated code uses. */
double fl_div(double a, double b) { return a / b; }
double fl_fma(double a, double b, double c) { return __builtin_fma(a, b, c); }
double fl_sqrt(double a) { return __builtin_sqrt(a); }
double fl_floor(double a) { return __builtin_floor(a); }

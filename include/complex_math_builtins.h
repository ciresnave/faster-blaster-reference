#ifndef COMPLEX_MATH_BUILTINS_H
#define COMPLEX_MATH_BUILTINS_H

/* C23 native complex number support using Clang built-in functions
 * Clang recognizes these complex functions as intrinsics when compiling C99/C23.
 * These extern declarations prevent "undeclared function" warnings.
 */

/* Clang built-in complex math functions that work with C99/C23 native _Complex */
double cabs(double _Complex);
float cabsf(float _Complex);
double creal(double _Complex);
float crealf(float _Complex);
double cimag(double _Complex);
float cimagf(float _Complex);

#endif /* COMPLEX_MATH_BUILTINS_H */

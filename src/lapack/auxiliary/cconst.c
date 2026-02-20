/**
 * @file cconst.c
 * @brief Complex constants
 */

#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"
#include <math.h>

LAPACK_AUX float_complex cconst_ref(char name) {
  /* Return various complex constants */
  float _Complex result;
  __real__(result) = 0.0f;
  __imag__(result) = 0.0f;
  if (name == 'I' || name == 'i') {
    /* Imaginary unit */
    __real__(result) = 0.0f;
    __imag__(result) = 1.0f;
  } else if (name == 'O' || name == 'o') {
    /* Zero */
    __real__(result) = 0.0f;
    __imag__(result) = 0.0f;
  } else if (name == 'U' || name == 'u') {
    /* One */
    __real__(result) = 1.0f;
    __imag__(result) = 0.0f;
  }
  return result;
}



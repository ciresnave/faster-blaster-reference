/**
 * @file ilauplo.c
 * @brief ILAUPLO - Convert UPLO character to integer
 * Returns: 0='U' (upper), 1='L' (lower)
 */

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT int ilauplo_(const char *uplo) {
  if (*uplo == 'U' || *uplo == 'u') {
    return 121; // 'U'
  } else if (*uplo == 'L' || *uplo == 'l') {
    return 122; // 'L'
  }
  return -1; // Invalid
}




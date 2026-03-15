/**
 * @file iladiag.c
 * @brief ILADIAG - Convert DIAG character to integer
 * Returns: 0='N' (non-unit), 1='U' (unit)
 */

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT int iladiag_(const char *diag) {
  if (*diag == 'N' || *diag == 'n') {
    return 131; // 'N'
  } else if (*diag == 'U' || *diag == 'u') {
    return 132; // 'U'
  }
  return -1; // Invalid
}




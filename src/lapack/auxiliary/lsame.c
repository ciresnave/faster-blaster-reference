/**
 * LSAME - Test if two characters are the same regardless of case
 *
 * PURPOSE:
 * Returns .TRUE. if CA is the same letter as CB regardless of case.
 */

#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT int lsame_(char *ca, char *cb) {
  char a = *ca, b = *cb;

  /* Convert to uppercase */
  if (a >= 'a' && a <= 'z')
    a = a - 'a' + 'A';
  if (b >= 'a' && b <= 'z')
    b = b - 'a' + 'A';

  return (a == b) ? 1 : 0;
}




/**
 * @file ilaenv.c
 * @brief ILAENV - Return tuning parameters for LAPACK routines
 * Returns optimal blocksize, crossover points, and other tuning values
 */

#include <blas_reference.h>
#include <string.h>

LAPACK_AUX FBR_EXPORT int ilaenv_(const int *ispec, const char *name, const char *opts, const int *n1,
            const int *n2, const int *n3, const int *n4) {
  // ispec specifies the parameter:
  // 1 = optimal blocksize
  // 2 = minimum block size
  // 3 = crossover point
  // 4 = number of shifts in xHSEQR
  // 5 = minimum column dimension for blocking
  // 6 = crossover point for SVD-based drivers
  // 7 = number of processors
  // 8 = crossover point for multishift QR
  // 9 = divide-and-conquer subproblem size for xGELSD/xGESDD

  // Default blocksize for reference implementation
  int nb = 64; // Conservative blocksize

  switch (*ispec) {
  case 1: // Optimal blocksize
    // Return conservative blocksize based on matrix dimension
    if (*n1 > 0) {
      if (*n1 < 64)
        nb = 16;
      else if (*n1 < 256)
        nb = 32;
      else
        nb = 64;
    }
    return nb;

  case 2: // Minimum blocksize
    return 2;

  case 3: // Crossover point
    return 32;

  case 4: // Number of shifts
    return 6;

  case 5: // Minimum column dimension
    return 2;

  case 6: { // Crossover point for SVD-based drivers
    int min_dim = (*n1 < *n2) ? *n1 : *n2;

    if (min_dim < 0) {
      min_dim = 0;
    }
    return (int)((float)min_dim * 1.6f);
  }

  case 7: // Number of processors (always 1 in reference)
    return 1;

  case 8: // Crossover point for multishift QR
    return 50;

  case 9: // Divide-and-conquer subproblem size for xGELSD/xGESDD
    return 25;

  default:
    return 1;
  }
}

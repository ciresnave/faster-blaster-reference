/* CPTTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cpttrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpttrf: no-underscore C alias for Fortran-convention cpttrf_ */
void cpttrf(int *info) {
    cpttrf_(info);
}

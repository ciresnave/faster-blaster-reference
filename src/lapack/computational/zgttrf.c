/* ZGTTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zgttrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgttrf: no-underscore C alias for Fortran-convention zgttrf_ */
void zgttrf(int *info) {
    zgttrf_(info);
}

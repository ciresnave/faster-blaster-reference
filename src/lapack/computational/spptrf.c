/* SPPTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void spptrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* spptrf: no-underscore C alias for Fortran-convention spptrf_ */
void spptrf(int *info) {
    spptrf_(info);
}

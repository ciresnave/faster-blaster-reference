/* DPPTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dpptrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dpptrf: no-underscore C alias for Fortran-convention dpptrf_ */
void dpptrf(int *info) {
    dpptrf_(info);
}

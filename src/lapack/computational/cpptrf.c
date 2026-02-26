/* CPPTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cpptrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpptrf: no-underscore C alias for Fortran-convention cpptrf_ */
void cpptrf(int *info) {
    cpptrf_(info);
}

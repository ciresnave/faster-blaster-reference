/* CPPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cpptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpptri: no-underscore C alias for Fortran-convention cpptri_ */
void cpptri(int *info) {
    cpptri_(info);
}

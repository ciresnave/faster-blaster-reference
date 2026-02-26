/* STPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void stptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stptri: no-underscore C alias for Fortran-convention stptri_ */
void stptri(int *info) {
    stptri_(info);
}

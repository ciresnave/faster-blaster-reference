/* DPPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dpptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dpptri: no-underscore C alias for Fortran-convention dpptri_ */
void dpptri(int *info) {
    dpptri_(info);
}

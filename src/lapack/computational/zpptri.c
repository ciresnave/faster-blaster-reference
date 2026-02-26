/* ZPPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zpptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpptri: no-underscore C alias for Fortran-convention zpptri_ */
void zpptri(int *info) {
    zpptri_(info);
}

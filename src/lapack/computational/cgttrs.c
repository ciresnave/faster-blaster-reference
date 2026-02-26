/* CGTTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cgttrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgttrs: no-underscore C alias for Fortran-convention cgttrs_ */
void cgttrs(int *info) {
    cgttrs_(info);
}

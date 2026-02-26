/* CGBEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cgbequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgbequ: no-underscore C alias for Fortran-convention cgbequ_ */
void cgbequ(int *info) {
    cgbequ_(info);
}

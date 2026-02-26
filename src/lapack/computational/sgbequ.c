/* SGBEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void sgbequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sgbequ: no-underscore C alias for Fortran-convention sgbequ_ */
void sgbequ(int *info) {
    sgbequ_(info);
}

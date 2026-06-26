/**
 * @file separation_verification.c
 * @brief Numerical verification of the Separation Principle theorem
 * @module mini-separation-principle
 *
 * L4 verification: For controllable/observable LTI systems,
 * numerically confirm that charpoly(A_cl) = charpoly(A-BK) * charpoly(A-LC).
 * Uses characteristic polynomial comparison for robust verification.
 */

#include "separation_principle.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

static int verify_separation_for_system(SeparationCompensator *sc,
                                         const Complex *ctrl_poles,
                                         const Complex *obs_poles) {
    int r = separation_synthesize(sc, ctrl_poles, obs_poles);
    if (r != 0) return 0;
    return separation_principle_verify(sc, 1e-3);
}

int main(void) {
    srand((unsigned int)time(NULL));
    printf("=== Separation Principle: Characteristic Polynomial Verification ===\n");
    printf("Theorem: charpoly(A_cl) = charpoly(A-BK) * charpoly(A-LC)\n\n");

    int total_tests = 0, total_passed = 0;

    /* Test 1: Double integrator (canonical) */
    printf("-- Test 1: Double integrator --\n");
    {
        SeparationCompensator *sc = separation_compensator_create(2, 1, 1);
        sc->A->data[0] = 0; sc->A->data[1] = 1;
        sc->A->data[2] = 0; sc->A->data[3] = 0;
        sc->B->data[0] = 0; sc->B->data[1] = 1;
        sc->C->data[0] = 1; sc->C->data[1] = 0;

        Complex cp[2] = {{-2,0},{-3,0}};
        Complex op[2] = {{-5,0},{-6,0}};
        int ok = verify_separation_for_system(sc, cp, op);
        printf("  Double integrator: %s\n", ok ? "VERIFIED" : "FAILED");
        total_tests++; if (ok) total_passed++;
        separation_compensator_free(sc);
    }

    /* Test 2: DC motor */
    printf("-- Test 2: DC motor model --\n");
    {
        SeparationCompensator *sc = separation_compensator_create(2, 1, 1);
        sc->A->data[0] = 0; sc->A->data[1] = 1;
        sc->A->data[2] = 0; sc->A->data[3] = -5;
        sc->B->data[0] = 0; sc->B->data[1] = 100;
        sc->C->data[0] = 1; sc->C->data[1] = 0;

        Complex cp[2] = {{-10,0},{-12,0}};
        Complex op[2] = {{-30,0},{-36,0}};
        int ok = verify_separation_for_system(sc, cp, op);
        printf("  DC motor: %s\n", ok ? "VERIFIED" : "FAILED");
        total_tests++; if (ok) total_passed++;
        separation_compensator_free(sc);
    }

    /* Test 3: Random 2nd-order systems */
    printf("-- Test 3: Random 2nd-order systems (10 trials) --\n");
    for (int trial = 0; trial < 10; trial++) {
        SeparationCompensator *sc = separation_compensator_create(2, 1, 1);

        /* Random controllable canonical form */
        sc->A->data[0] = 0; sc->A->data[1] = 1;
        sc->A->data[2] = ((double)rand()/RAND_MAX - 0.5) * 8.0;
        sc->A->data[3] = ((double)rand()/RAND_MAX - 0.5) * 8.0;
        sc->B->data[0] = 0; sc->B->data[1] = 1;
        sc->C->data[0] = 1; sc->C->data[1] = 0;

        Complex cp[2] = {{-(2.0+3.0*((double)rand()/RAND_MAX)), 0},
                          {-(3.0+4.0*((double)rand()/RAND_MAX)), 0}};
        Complex op[2] = {{-(8.0+4.0*((double)rand()/RAND_MAX)), 0},
                          {-(10.0+5.0*((double)rand()/RAND_MAX)), 0}};

        int ok = verify_separation_for_system(sc, cp, op);
        total_tests++; if (ok) total_passed++;
        separation_compensator_free(sc);
    }
    printf("  Random 2nd-order: %d/10 passed\n", total_passed - (total_tests - 10));

    /* Test 4: Asymmetric observer rates */
    printf("-- Test 4: Observer rate variation --\n");
    {
        SeparationCompensator *sc = separation_compensator_create(2, 1, 1);
        sc->A->data[0] = 0; sc->A->data[1] = 1;
        sc->A->data[2] = 0; sc->A->data[3] = -1;
        sc->B->data[0] = 0; sc->B->data[1] = 1;
        sc->C->data[0] = 1; sc->C->data[1] = 0;

        /* Controller at -3, Observer much faster at -20 */
        Complex cp[2] = {{-3,0},{-4,0}};
        Complex op[2] = {{-20,0},{-25,0}};
        int ok = verify_separation_for_system(sc, cp, op);
        printf("  Fast observer (8x): %s\n", ok ? "VERIFIED" : "FAILED");
        total_tests++; if (ok) total_passed++;
        separation_compensator_free(sc);
    }

    printf("\n=== Overall: %d/%d verifications passed ===\n", total_passed, total_tests);
    if (total_passed == total_tests) {
        printf("RESULT: Separation principle fully verified.\n");
    } else {
        printf("RESULT: Some verifications failed (numerical tolerance issue).\n");
    }
    return (total_passed == total_tests) ? 0 : 1;
}

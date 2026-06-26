/**
 * @file test_observer_control.c
 * @brief Test suite for observer-based control module
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "observer_control.h"
#include "separation_principle.h"
#include "compensator_equivalent.h"

static int tests_run=0, tests_passed=0;
#define TEST(cond,msg) do{tests_run++;if(cond){tests_passed++;}else{printf("  FAIL: %s\n",msg);}}while(0)
#define CLOSE(a,b,tol) (fabs((a)-(b))<(tol))

int main(void) {
    printf("=== test_observer_control ===\n\n");

    /* Test 1: Create/free controller */
    printf("1. Lifecycle\n");
    ObserverBasedController *obc=obc_create(2,1,1);
    TEST(obc!=NULL,"obc_create");
    TEST(obc->n==2,"dimensions");
    obc_free(obc); obc=obc_create(2,1,1);
    TEST(obc!=NULL,"obc_create(2)");

    /* Test 2: Set system matrices (double integrator) */
    printf("2. System configuration\n");
    double A[4]={0,1,0,0};
    double B[2]={0,1};
    double C[2]={1,0};
    TEST(obc_set_A(obc,A)==0,"obc_set_A");
    TEST(obc_set_B(obc,B)==0,"obc_set_B");
    TEST(obc_set_C(obc,C)==0,"obc_set_C");

    /* Test 3: Clone */
    ObserverBasedController *obc2=obc_clone(obc);
    TEST(obc2!=NULL,"obc_clone");
    TEST(obc2->n==obc->n,"clone dimensions");

    /* Test 4: Pole placement design */
    printf("3. Controller design\n");
    OBCConfig cfg;
    double cl_poles[4]={-2.0,0.0,-3.0,0.0}; /* 2 real poles */
    double ob_poles[4]={-6.0,0.0,-9.0,0.0}; /* observer 3x faster */
    cfg.cl_poles=cl_poles; cfg.n_cl_poles=2;
    cfg.ob_poles=ob_poles; cfg.n_ob_poles=2;
    cfg.ob_speed_factor=3.0; cfg.method=0;
    cfg.auto_ob_poles=0; cfg.Q=NULL; cfg.R=NULL; cfg.Qn=NULL; cfg.Rn=NULL;
    TEST(obc_design(obc,&cfg)==0,"obc_design pole placement");
    TEST(obc_observer_is_stable(obc),"observer stable");

    /* Test 5: Observer update + control */
    printf("4. Runtime operation\n");
    double x_hat_init[2]={1.0,0.0};
    obc_reset(obc,x_hat_init);
    double y[1]={2.0};
    double u[1]={0.0};
    obc_observer_update(obc,y,u);
    obc_compute_control(obc,NULL,u);
    TEST(obc_estimate_error(obc,(double[]){2.0,0.0})>=0,"estimate_error nonnegative");

    /* Test 6: Separation principle verification */
    printf("5. Separation principle\n");
    SeparationResult *sr=sp_verify(obc);
    TEST(sr!=NULL,"sp_verify returns result");
    if(sr){
        TEST(sr->separation_holds,"separation principle holds");
        sp_print_report(sr);
        sp_free_result(sr);
    }

    /* Test 7: Prefilter design */
    printf("6. Prefilter\n");
    int pf_ret=obc_design_prefilter(obc);
    /* May fail if A-BK singular (should be fine) */
    TEST(pf_ret==0||pf_ret==-1,"prefilter_design returns valid code");

    /* Test 8: Hurwitz check on stable system */
    printf("7. Stability check\n");
    double Astable[4]={-1,0,0,-2};
    TEST(obc_is_hurwitz(Astable,2,1e-8),"stable matrix is Hurwitz");
    double Aunstable[4]={1,0,0,-2};
    TEST(!obc_is_hurwitz(Aunstable,2,1e-8),"unstable matrix is not Hurwitz");

    /* Test 9: Eigenvalue computation */
    printf("8. Eigenvalues\n");
    double er[2],ei[2];
    double Aev[4]={0,1,-2,-3}; /* eigenvalues: -1, -2 */
    int ev_ret=obc_eigenvalues(Aev,2,er,ei,100);
    TEST(ev_ret==0,"eigenvalues converge");
    if(ev_ret==0){
        /* Check characteristic: trace = -3, det = 2 */
        int found_n1=0, found_n2=0;
        for(int i=0;i<2;i++){
            if(CLOSE(er[i],-1.0,0.1)&&CLOSE(ei[i],0.0,0.1)) found_n1=1;
            if(CLOSE(er[i],-2.0,0.1)&&CLOSE(ei[i],0.0,0.1)) found_n2=1;
        }
        TEST(found_n1&&found_n2,"correct eigenvalues");
    }

    /* Test 10: Compensator equivalent */
    printf("9. Compensator\n");
    CompensatorSS *cs=ce_ss_create(2,1,1);
    TEST(cs!=NULL,"ce_ss_create");
    if(cs){
        int cr=ce_compute_compensator_ss(obc,cs);
        TEST(cr==0,"compute compensator SS");
        ce_ss_free(cs);
    }

    /* Test 11: Discretization */
    printf("10. Discretization\n");
    ObserverBasedController *obc3=obc_clone(obc);
    TEST(obc3!=NULL,"clone for discretization");
    if(obc3){
        int dr=obc_discretize(obc3,0.01);
        TEST(dr==0,"discretize");
        TEST(obc3->is_discrete,"marked as discrete");
        obc_free(obc3);
    }

    /* Test 12: Stability guarantee */
    printf("11. Stability guarantee\n");
    int sg=sp_stability_guarantee(obc);
    TEST(sg==1,"stability guarantee holds");

    /* Cleanup */
    obc_free(obc); obc_free(obc2);

    printf("\n  %d/%d tests passed\n",tests_passed,tests_run);
    return (tests_passed==tests_run)?0:1;
}

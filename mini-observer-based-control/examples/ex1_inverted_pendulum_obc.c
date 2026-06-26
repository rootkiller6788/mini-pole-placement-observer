/**
 * @example ex1_inverted_pendulum_obc.c
 * @brief Inverted pendulum stabilization with observer-based control
 *
 * Canonical problem (L6): observer-based output feedback for an
 * unstable system where not all states are directly measurable.
 *
 * System: theta_ddot = (g/l)*theta + (1/(m*l^2))*u
 * Measurement: theta only (angular position)
 * Observer estimates: theta and theta_dot
 */
#include <stdio.h>
#include <math.h>
#include "observer_control.h"
#include "separation_principle.h"

int main(void) {
    printf("=== Inverted Pendulum Observer-Based Control ===\n\n");
    double g=9.81, l=0.5, m=0.2;
    double A[4]={0, 1, g/l, 0};
    double B[2]={0, 1.0/(m*l*l)};
    double C[2]={1, 0};

    ObserverBasedController *pend=obc_create(2,1,1);
    obc_set_system(pend,A,B,C);

    OBCConfig cfg;
    double cl_poles[4]={-3.0,0.0,-4.0,0.0}; /* damping ratio ~1 */
    double ob_poles[4]={-9.0,0.0,-12.0,0.0}; /* 3x faster observer */
    cfg.cl_poles=cl_poles; cfg.n_cl_poles=2;
    cfg.ob_poles=ob_poles; cfg.n_ob_poles=2;
    cfg.ob_speed_factor=3.0; cfg.method=0; cfg.auto_ob_poles=0;
    cfg.Q=NULL; cfg.R=NULL; cfg.Qn=NULL; cfg.Rn=NULL;

    if(obc_design(pend,&cfg)!=0){
        printf("Design failed!\n"); obc_free(pend); return 1;
    }
    printf("K = [%.4f, %.4f]\n",pend->K[0],pend->K[1]);
    printf("L = [%.4f; %.4f]\n",pend->L[0],pend->L[1]);

    SeparationResult *sr=sp_verify(pend);
    if(sr){
        printf("Separation error: %.2e (holds: %s)\n",
               sr->separation_error, sr->separation_holds?"YES":"NO");
        sp_free_result(sr);
    }

    printf("\nSimulating...\n");
    OBCSimConfig sc; sc.t_start=0; sc.t_end=3.0; sc.dt=0.01;
    double x0[2]={0.3, 0.0}; /* initial angle = 0.3 rad */
    sc.x0=x0; sc.x_hat0=NULL; sc.r=NULL; sc.max_steps=1000;
    int nsteps;
    OBCSimStep *steps=obc_simulate(pend,A,B,C,&sc,&nsteps);

    printf("  t      theta     theta_dot  theta_hat  thetad_hat  u\n");
    for(int i=0;i<nsteps;i+=30){
        printf("%6.2f %9.4f %9.4f %9.4f %10.4f %9.4f\n",
               steps[i].t, steps[i].x[0], steps[i].x[1],
               steps[i].x_hat[0], steps[i].x_hat[1], steps[i].u[0]);
    }

    double final_err=obc_vec_norm_diff(steps[nsteps-1].x,steps[nsteps-1].x_hat,2);
    printf("\nFinal estimation error: %.2e\n",final_err);
    printf("Final state: [%.4f, %.4f]\n",steps[nsteps-1].x[0],steps[nsteps-1].x[1]);

    obc_sim_free(steps,nsteps);
    obc_free(pend);
    printf("\nDone.\n");
    return 0;
}

/**
 * @example ex3_quadrotor_attitude_obc.c
 * @brief Quadrotor attitude control with observer-based output feedback
 *
 * L7 Application: Quadrotor roll/pitch axis stabilization using
 * observer-based control. Only angular rate is measured (gyro),
 * observer estimates both angle and rate for full-state feedback.
 *
 * Simplified single-axis model:
 *   d(angle)/dt = rate
 *   d(rate)/dt = (l/J)*u  (control moment)
 *   y = rate  (gyro measurement)
 */
#include <stdio.h>
#include <math.h>
#include "observer_control.h"
#include "separation_principle.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("=== Quadrotor Attitude Observer-Based Control ===\n\n");
    double l=0.225, J=0.015; /* arm length, moment of inertia */
    double A[4]={0, 1, 0, 0}; /* angle, rate */
    double B[2]={0, l/J};
    double C[2]={1, 0}; /* measure angle (camera/IMU), observe rate */

    ObserverBasedController *quad=obc_create(2,1,1);
    obc_set_system(quad,A,B,C);

    OBCConfig cfg;
    /* Desired: natural freq 5 rad/s, damping 0.7 -> poles at -3.5 +/- j3.57 */
    double cl_poles[4]={-3.5,3.57,-3.5,-3.57};
    /* Observer 5x faster */
    double ob_poles[4]={-17.5,17.85,-17.5,-17.85};
    cfg.cl_poles=cl_poles; cfg.n_cl_poles=2;
    cfg.ob_poles=ob_poles; cfg.n_ob_poles=2;
    cfg.ob_speed_factor=5.0; cfg.method=0; cfg.auto_ob_poles=0;
    cfg.Q=NULL; cfg.R=NULL; cfg.Qn=NULL; cfg.Rn=NULL;

    if(obc_design(quad,&cfg)!=0){
        printf("Design failed!\n"); obc_free(quad); return 1;
    }
    printf("K = [%.4f, %.4f]\n",quad->K[0],quad->K[1]);
    printf("L = [%.4f; %.4f]\n\n",quad->L[0],quad->L[1]);

    /* Verify separation */
    SeparationResult *sr=sp_verify(quad);
    if(sr){
        printf("Separation check: error=%.2e holds=%s\n",
               sr->separation_error,sr->separation_holds?"YES":"NO");
        printf("CL poles: FB={%.2f,%.2f} OB={%.2f,%.2f}\n",
               sr->fb_eig_re[0],sr->fb_eig_re[1],sr->ob_eig_re[0],sr->ob_eig_re[1]);
        sp_free_result(sr);
    }

    /* Simulate recovery from initial angle offset */
    printf("\nSimulating attitude recovery (initial 15 deg angle)...\n");
    OBCSimConfig sc; sc.t_start=0; sc.t_end=2.0; sc.dt=0.005;
    double x0[2]={15.0*M_PI/180.0, 0.0}; /* 15 degrees */
    double xh0[2]={0.0, 0.0}; /* observer starts at zero */
    sc.x0=x0; sc.x_hat0=xh0; sc.r=NULL; sc.max_steps=1000;
    int nsteps;
    OBCSimStep *steps=obc_simulate(quad,A,B,C,&sc,&nsteps);

    printf("  t      angle_deg  rate      angle_hat  rate_hat   u\n");
    for(int i=0;i<nsteps;i+=20){
        printf("%6.2f %9.4f %9.4f %9.4f %9.4f %9.4f\n",
               steps[i].t,
               steps[i].x[0]*180.0/M_PI, steps[i].x[1],
               steps[i].x_hat[0]*180.0/M_PI, steps[i].x_hat[1],
               steps[i].u[0]);
    }

    printf("\nFinal attitude: %.2f deg, Final rate: %.4f rad/s\n",
           steps[nsteps-1].x[0]*180.0/M_PI, steps[nsteps-1].x[1]);
    printf("Observer converged: angle err=%.4f deg\n",
           (steps[nsteps-1].x[0]-steps[nsteps-1].x_hat[0])*180.0/M_PI);

    obc_sim_free(steps,nsteps);
    obc_free(quad);
    printf("\nDone.\n");
    return 0;
}

/**
 * @example ex2_dc_motor_obc.c
 * @brief DC motor speed control with observer-based state feedback
 *
 * Canonical problem (L6/L7): DC motor servo control where only
 * angular position is measured. Observer estimates both position
 * and velocity for full-state feedback.
 *
 * System: J*dw/dt + b*w = K_t*i, L*di/dt + R*i = V - K_e*w
 * Simplified first-order: dx/dt = -a*x + b*u, y = x
 * Extended second-order model with unmeasured load torque.
 */
#include <stdio.h>
#include <math.h>
#include "observer_control.h"
#include "compensator_equivalent.h"

int main(void) {
    printf("=== DC Motor Observer-Based Control ===\n\n");
    /* DC motor parameters: J=0.01, b=0.1, K=0.01, R=1, L=0.5 */
    /* State: [angular velocity (rad/s), current (A)] */
    double A[4]={-10, 1, -0.02, -2};
    double B[2]={0, 2};
    double C[2]={1, 0}; /* measure velocity only */

    ObserverBasedController *motor=obc_create(2,1,1);
    obc_set_system(motor,A,B,C);

    OBCConfig cfg;
    double cl_poles[4]={-5.0,0.0,-8.0,0.0};
    double ob_poles[4]={-15.0,0.0,-24.0,0.0};
    cfg.cl_poles=cl_poles; cfg.n_cl_poles=2;
    cfg.ob_poles=ob_poles; cfg.n_ob_poles=2;
    cfg.ob_speed_factor=3.0; cfg.method=0; cfg.auto_ob_poles=0;
    cfg.Q=NULL; cfg.R=NULL; cfg.Qn=NULL; cfg.Rn=NULL;

    if(obc_design(motor,&cfg)!=0){
        printf("Design failed!\n"); obc_free(motor); return 1;
    }

    /* Compute equivalent compensator */
    CompensatorSS *cs=ce_ss_create(2,1,1);
    ce_compute_compensator_ss(motor,cs);
    CompensatorTF *tf=ce_tf_create(1,2);
    ce_compute_compensator_tf(motor,tf);

    printf("State feedback gain K = [%.4f, %.4f]\n",motor->K[0],motor->K[1]);
    printf("Observer gain L = [%.4f; %.4f]\n",motor->L[0],motor->L[1]);
    printf("Equivalent compensator:\n"); ce_print_tf(tf);

    /* Step response simulation */
    printf("\nStep response (reference = 10 rad/s):\n");
    OBCSimConfig sc; sc.t_start=0; sc.t_end=2.0; sc.dt=0.005;
    sc.x0=NULL; /* zero initial */
    sc.x_hat0=NULL;
    double r[1]={10.0}; /* reference speed = 10 rad/s */
    sc.r=r; sc.max_steps=1000;
    int nsteps;
    OBCSimStep *steps=obc_simulate(motor,A,B,C,&sc,&nsteps);

    printf("  t      speed     current   speed_hat  curr_hat   u\n");
    for(int i=0;i<nsteps;i+=40){
        printf("%6.2f %9.4f %9.4f %9.4f %9.4f %9.4f\n",
               steps[i].t, steps[i].x[0], steps[i].x[1],
               steps[i].x_hat[0], steps[i].x_hat[1], steps[i].u[0]);
    }

    printf("\nSteady-state speed: %.4f rad/s (target: 10)\n",
           steps[nsteps-1].x[0]);

    obc_sim_free(steps,nsteps);
    ce_tf_free(tf); ce_ss_free(cs);
    obc_free(motor);
    printf("\nDone.\n");
    return 0;
}

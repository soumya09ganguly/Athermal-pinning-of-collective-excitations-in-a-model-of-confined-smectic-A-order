/* Two_Duffing_Oscillators_RK4.c Title: Fourth-order Runge-Kutta Method */
/* Description:	Runge-Kutta method is used to integrate two coupled Duffing oscillators */
/* Date: 04/09/2019 */	

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>

#define PI           M_PI 
#define TMAX         100*PI
#define SQUARE(x)    ( (x) * (x) )
#define CUBE(x)      ( (x) * (x) * (x) )
#define FOUR(x)      ( (x) * (x) * (x) * (x) )

void Bifurcate();

int main(int argc, char** argv)
{
        Bifurcate();
	return 0;
}
/*------------------------------------------------------------------------------------------------------------------------------------------------------------*/
void Bifurcate(void)
{
        unsigned int N = 2;
	double t = 0.f, h = 0.2f;
	double error = 0;
	double x1[2],x2[2],x3[2],x4[2],X[2];
	double v1[2],v2[2],v3[2],v4[2],V[2];
	double E = 0.f;
	double epsilon_p,delta,kappa,J12XI0;
        double X10,X1dot0,X20,X2dot0;
        short int spin[N];

        X10 = 0.f; X1dot0 = 0.f; X20 = 0.f; X2dot0 = 0.1f;
	epsilon_p = 1e-2; delta = 0.5f; kappa = 1.f, J12XI0 = 0.1f;
 
	spin[0] = 1;    
	spin[1] = 1;

	X[0] = X10;     
	V[0] = X1dot0;	 
	X[1] = X20;     
	V[1] = X2dot0;  
        FILE *fp = fopen("data_Output.txt", "w+");
                /* fprintf(fp, " t \t x(t) \t v(t) \t E(t) \n"); */

	/* The main loop */
	while(t < 0.4) {
                //if (t >= 100.f) p = 1e-2; 
		x1[0] =  h*V[0];    /* oscillators->velocity */
		v1[0] = -h*( (delta - epsilon_p*t)*X[0] + kappa*CUBE(X[0]) + J12XI0*spin[0]*spin[1]*X[1] );
                       /* f(oscillators->position) */

		x1[1] =  h*V[1]; /* oscillators->velocity */
		v1[1] = -h*( (delta - epsilon_p*t)*X[1] + kappa*CUBE(X[1]) + J12XI0*spin[0]*spin[1]*X[0] );
                       /* f(oscillators->position) */

		x2[0] =  h*(V[0] + 0.5f*v1[0]); /* (oscillators->velocity + 0.5*oscillators->v1 ) */
		v2[0] = -h*( (delta - epsilon_p*t)*(X[0] + 0.5f*x1[0]) + kappa*CUBE(X[0] + 0.5f*x1[0]) + 
				J12XI0*spin[0]*spin[1]*(X[1] + 0.5f*x1[1]) );
                       /* f(oscillators->position + 0.5*oscillators->x1 ) */

		x2[1] =  h*(V[1] + 0.5f*v1[1]); /* (oscillators->velocity + 0.5*oscillators->v1 ) */
		v2[1] = -h*( (delta - epsilon_p*t)*(X[1] + 0.5f*x1[1]) + kappa*CUBE(X[1] + 0.5f*x1[1]) + 
				J12XI0*spin[0]*spin[1]*(X[0] + 0.5*x1[0]) );
                         /* f(oscillators->position + 0.5*oscillators->x1 ) */

		x3[0] =  h*(V[0] + 0.5f*v2[0]); /* (oscillators->velocity + 0.5*oscillators->v2 ) */
		v3[0] = -h*( (delta - epsilon_p*t)*(X[0] + 0.5f*x2[0]) + kappa*CUBE(X[0] + 0.5f*x2[0]) + 
				J12XI0*spin[0]*spin[1]*(X[1] + 0.5*x2[1]) );
                         /* f(oscillators->position + 0.5*oscillators->x2 ) */

		x3[1] =  h*(V[1] + 0.5f*v2[1]); /* (oscillators->velocity + 0.5*oscillators->v2 ) */
		v3[1] = -h*( (delta - epsilon_p*t)*(X[1] + 0.5f*x2[1]) + kappa*CUBE(X[1] + 0.5f*x2[1]) + 
				J12XI0*spin[0]*spin[1]*(X[0] + 0.5*x2[0]) );
                         /* f(oscillators->position + 0.5*oscillators->x2 ) */

		x4[0] =  h*(V[0] + v3[0]); /* (oscillators->velocity + 0.5*oscillators->v3 ) */
		v4[0] = -h*( (delta - epsilon_p*t)*(X[0] + x3[0]) + kappa*CUBE(X[0] + x3[0]) + 
				J12XI0*spin[0]*spin[1]*(X[1] + x3[1]) );	
                         /* f(oscillators->position + 0.5*oscillators->x3 ) */

		x4[1] =  h*(V[1] + v3[1]); /* (oscillators->velocity + 0.5*oscillators->v3 ) */
		v4[1] = -h*( (delta - epsilon_p*t)*(X[1] + x3[1]) + kappa*CUBE(X[1] + x3[1]) + 
				J12XI0*spin[0]*spin[1]*(X[0] + x3[0]) );	
                         /* f(oscillators->position + 0.5*oscillators->x3 ) */

		X[0]  = X[0] + (x1[0] + 2.0f*(x2[0] + x3[0]) + x4[0])/6.0f;
		V[0]  = V[0] + (v1[0] + 2.0f*(v2[0] + v3[0]) + v4[0])/6.0f;
		X[1]  = X[1] + (x1[1] + 2.0f*(x2[1] + x3[1]) + x4[1])/6.0f;
		V[1]  = V[1] + (v1[1] + 2.0f*(v2[1] + v3[1]) + v4[1])/6.0f;
		t += h;
		fprintf(fp," %10.10lf %10.10lf %10.10lf %10.10lf %10.10lf \n",t,X[0],V[0],X[1],V[1]);
	}
        fclose(fp);
}
/*------------------------------------------------------------------------------------------------------------------------------------------------------------*/


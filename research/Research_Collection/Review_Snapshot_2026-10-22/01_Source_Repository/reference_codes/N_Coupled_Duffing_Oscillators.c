/* Two_Duffing_Oscillators_RK4.c Title: Fourth-order Runge-Kutta Method */
/* Description:	Runge-Kutta method is used to integrate two coupled Duffing oscillators */
/* Date: 04/09/2019 */	

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include <assert.h>
//#include "mersenne_inline.h"

#define PI           M_PI 
#define TMAX         50*PI
#define SQUARE(x)    ( (x) * (x) )
#define CUBE(x)      ( (x) * (x) * (x) )
#define FOUR(x)      ( (x) * (x) * (x) * (x) )

#define N   2

void initialize( double x1[], double x2[], double x3[], double x4[], double X[], 
                 double v1[], double v2[], double v3[], double v4[], double V[],
		 short int s[] );

void simulate_bifurcate( double, double, double, double, double, 
                         double x1[], double x2[], double x3[], double x4[], double X[], 
                         double v1[], double v2[], double v3[], double v4[], double V[], short int s[] );

double f_coupling( double, int, unsigned short int, double x1[], double x2[], double x3[], double x4[], double X[], 
                   double v1[], double v2[], double v3[], double v4[], double V[], short int s[]);

void print_variables( double, double x1[], double x2[], double x3[], double x4[], double X[], 
		 double v1[], double v2[], double v3[], double v4[], double V[], short int s[N] );

int main(int argc, char** argv)
{
        //seed_mersenne(1234);
	double h,epsilon_p,delta,kappa,J;
	double x1[N],x2[N],x3[N],x4[N],X[N];
	double v1[N],v2[N],v3[N],v4[N],V[N];
	double f1[N],f2[N],f3[N],f4[N];
        short int s[N];

	h = 0.2f; epsilon_p = 1e-2; delta = 0.5f; kappa = 1.f, J = 1.0f;

        initialize(x1,x2,x3,x4,X,v1,v2,v3,v4,V,s);
        simulate_bifurcate(h,epsilon_p,delta,kappa,J,x1,x2,x3,x4,X,v1,v2,v3,v4,V,s);
	return 0;
}
/*----------------------------------------------------------------------------------------------------------------------------*/
void initialize( double x1[N], double x2[N], double x3[N], double x4[N], double X[N], 
		 double v1[N], double v2[N], double v3[N], double v4[N], double V[N],
		 short int s[N] )
{
	int i;
	for(i = 0; i < N; ++i){
		x1[i] = x2[i] = x3[i] = x4[i] = 0.; // = X[i] = 1.f;
		v1[i] = v2[i] = v3[i] = v4[i] = 0.; // = V[i] = (double) i/100.f;
		s[i] = 1; 
	}
        X[0] = 0.f;
        V[0] = 0.f;
        X[1] = 0.f;
        V[1] = 0.1f;
        //X[2] = 0.f;
        //V[2] = 0.2f;
        //X[3] = 0.f;
        //V[3] = 0.f;

}
/*---------------------------------------------------------------------------------------------------------------------------*/
void simulate_bifurcate( double h, double epsilon_p, double delta, double kappa, double J, 
                         double x1[N], double x2[N], double x3[N], double x4[N], double X[N], 
                         double v1[N], double v2[N], double v3[N], double v4[N], double V[N], short int s[N] )
{
        int i;
	double t = 0.f;
        
	/* The temporal loop */
	while(t < 0.4){
		//if (t >= 100.f) p = 1e-2; 
		/*------------------------------------------------------------------------------------------------------------*/
		//char output_file[150];
		//sprintf(output_file, "Output_%d_oscillators.txt", i );
		//FILE* fp;
		//if( ( fp = fopen(output_file, "w+") ) == NULL ){
		//	fprintf(stderr,"Error: writing file!\n");
		//	exit(1);
		//}
		for(i = 0; i < N; ++i){
			x1[i] =  h*V[i];    /* oscillators->velocity */
			v1[i] = -h*( (delta - epsilon_p*t)*X[i] + kappa*CUBE(X[i]) ) 
				-h*J*s[i]*f_coupling(t,i,1,x1,x2,x3,x4,X,v1,v2,v3,v4,V,s); /* f(oscillators->position) */
			/*------------------------------------------------------------------------------------------------------------*/
			x2[i] =  h*( V[i] + 0.5f*v1[i] ); /* (oscillators->velocity + 0.5*oscillators->v1 ) */
			v2[i] = -h*( (delta - epsilon_p*t)*(X[i] + 0.5f*x1[i]) + kappa*CUBE(X[i] + 0.5f*x1[i]) ) 
				-h*J*s[i]*f_coupling(t,i,2,x1,x2,x3,x4,X,v1,v2,v3,v4,V,s); /* f(oscillators->position + 0.5*oscillators->x1 ) */
			/*------------------------------------------------------------------------------------------------------------*/
			x3[i] =  h*( V[i] + 0.5f*v2[i] ); /* (oscillators->velocity + 0.5*oscillators->v2 ) */
			v3[i] = -h*( (delta - epsilon_p*t)*(X[i] + 0.5f*x2[i]) + kappa*CUBE(X[i] + 0.5f*x2[i]) ) 
				-h*J*s[i]*f_coupling(t,i,3,x1,x2,x3,x4,X,v1,v2,v3,v4,V,s); /* f(oscillators->position + 0.5*oscillators->x2 ) */
			/*------------------------------------------------------------------------------------------------------------*/
			x4[i] =  h*( V[i] + v3[i] ); /* (oscillators->velocity + 0.5*oscillators->v3 ) */
			v4[i] = -h*( (delta - epsilon_p*t)*(X[i] + x3[i]) + kappa*CUBE(X[i] + x3[i]) )
				-h*J*s[i]*f_coupling(t,i,4,x1,x2,x3,x4,X,v1,v2,v3,v4,V,s); /* f(oscillators->position + 0.5*oscillators->x3 ) */
			/*------------------------------------------------------------------------------------------------------------*/
			X[i] = X[i] + (x1[i] + 2.0f*(x2[i] + x3[i]) + x4[i])/6.0f;
			V[i] = V[i] + (v1[i] + 2.0f*(v2[i] + v3[i]) + v4[i])/6.0f;
		//fprintf(fp," %10.10lf %10.10lf %10.10lf \n",t,X[i],V[i]);
		//fclose(fp);
		}
                print_variables(t,x1,x2,x3,x4,X,v1,v2,v3,v4,V,s);
		t += h;
		//printf(" %10.10lf %10.10lf %10.10lf %10.10lf %10.10lf\n",t,X[0],V[0],X[1],V[1]);
	}
}
/*---------------------------------------------------------------------------------------------------------------------*/
double f_coupling( double t, int i0, unsigned short int number, double x1[N], double x2[N], double x3[N], double x4[N], double X[N], 
                   double v1[N], double v2[N], double v3[N], double v4[N], double V[N], short int s[N] )
{
	int i;
        double f1,f2,f3,f4;
        f1 = f2 = f3 = f4 = 0.f;
        
	for(i = 0; i < N; ++i){
             if (i != i0){
             f1 += s[i]*X[i];
	     f2 += s[i]*(X[i] + 0.5*x1[i]);	
	     f3 += s[i]*(X[i] + 0.5*x2[i]);	
	     f4 += s[i]*(X[i] + x3[i]);	
             //printf("t: %10.10lf [%d] f1: %10.10lf f2: %10.10lf f3: %10.10lf f4: %10.10lf\n",t,i,f1,f2,f3,f4);
             }
	}
             //printf("---------------------------------------------------------------------------------------------------\n");

	switch( number ){
		case 1:
			{
				return(f1);
				break;
			}
		case 2:
			{
				return(f2);
				break;
			}
		case 3:
			{
				return(f3);
				break;
			}
		case 4:
			{
				return(f4);
				break;
			}
		default:
			assert( 0 );
	}

}
/*---------------------------------------------------------------------------------------------------------------------*/
void print_variables( double t, double x1[N], double x2[N], double x3[N], double x4[N], double X[N], 
		 double v1[N], double v2[N], double v3[N], double v4[N], double V[N], short int s[N] )
{
	int i;
	for(i = 0; i < N; ++i){
		printf("t: %10.10lf, p(%d) x1: %10.10lf x2: %10.10lf x3: %10.10lf x4: %10.10lf X: %10.10lf\n",t,i,x1[i],x2[i],x3[i],x4[i],X[i]);
		printf("t: %10.10lf, p(%d) v1: %10.10lf v2: %10.10lf v3: %10.10lf v4: %10.10lf V: %10.10lf\n",t,i,v1[i],v2[i],v3[i],v4[i],V[i]);
	}
                printf("---------------------------------------------------------------------------------------------------\n");
}
/*---------------------------------------------------------------------------------------------------------------------------*/

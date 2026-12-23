/* Three dimensional Heisenberg Fieldss on a 2-D lattice with periodic boundary conditions (PBC) */

/*-----------------------------------*/
/*      ^      ^      ^      ^       */
/*      |      |      |      |       */
/* --> (0,3)  (1,3)  (2,3)  (3,3) -->*/
/* --> (0,2)  (1,2)  (2,2)  (3,2) -->*/
/* --> (0,1)  (1,1)  (2,1)  (3,1) -->*/
/* --> (0,0)  (1,0)  (2,0)  (3,0) -->*/
/*      ^      ^      ^      ^       */
/*      |      |      |      |       */
/*-----------------------------------*/

/*---------------------------------------------------------------------------------------------------------------------------------------------*/
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <stdarg.h>
#include <time.h>

#define ABS(x)           ( abs(x) )
#define SQUARE(x)        ( (x) * (x) )
#define SQRT(x)          ( sqrt(x) )
#define LENGTH(x,y,z)    ( SQRT( SQUARE(x) + SQUARE(y) + SQUARE(z) ) )
#define EXP(x)           ( exp(x) )
#define LOG(x)           ( log(x) )
#define SIN(x)           ( sin(x) )
#define COS(x)           ( cos(x) )
#define TAN(x)           ( tan(x) )

#define SIZE             8
#define SIZE2            (SIZE*SIZE)

#define ZERO             1e-16

#define ONE              0
#define TWO              1
#define THREE            2
#define FOUR             3
#define FIVE             4
#define SIX              5
#define SEVEN            6
#define EIGHT            7
#define NINE             8

#define SL1              0
#define SL2              1
#define SL3              2
#define SL4              3

#define X                0
#define Y                1
#define Z                2

#define DM               0.5f
#define JM               0.5f
#define ALPHA            0.5f
#define GAMMA            0.25f
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
typedef struct {
	double M[3]; 
	double P[3]; 
	double B[3]; 
} Fields;
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
typedef struct {
	int lx,ly,lz;
	Fields *fields;
} Lattice2d;
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
void        clean_lattice( Lattice2d* lattice);
void        create_lattice( Lattice2d* lattice, const int, const int );
void        destroy_lattice( Lattice2d* lattice );
inline int  linear_index( Lattice2d const* lattice, const unsigned int, const unsigned int );
inline      Fields* get_fields( Lattice2d* lattice, const unsigned int, const unsigned int );
void        initialize_fields(Lattice2d* lattice);
void        set_magnetic_field(Lattice2d* lattice);
void        simulate(Lattice2d* lattice, double, double, double);
double      torque(Lattice2d* lattice, unsigned short int, int, int, double, double, double);
double      print_state(Lattice2d* lattice);
double      cross(unsigned short int, double, double, double, double, double, double);
double      Magnetization2(double, double, double);
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
int main(int argc, char** argv)
{
	double t0,dt,tf;
	t0 = 0.f; dt = 0.01, tf = 1.0f;
	Lattice2d lattice;
	create_lattice(&lattice,SIZE,SIZE);
	initialize_fields(&lattice); /* initialize_magnetic_field(&lattice); */
	//print_state(&lattice);
	simulate(&lattice,t0,dt,tf);
	destroy_lattice(&lattice);
	return(0);
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
void initialize_magnetic_field(Lattice2d* lattice)
{
	assert( lattice != NULL );
	for( int x = 0; x < lattice->lx; ++x ){
		for( int y = 0; y < lattice->ly; ++y ){
			Fields* fields = get_fields(lattice,x,y);
			fields->B[X] = ZERO;
			fields->B[Y] = ZERO;
			fields->B[Z] = 10.f;
		}
	}
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
void initialize_fields(Lattice2d* lattice)
{
	assert( lattice != NULL );
	Fields  *fields0, *fields1, *fields2, *fields3, *fields4;
	for( int x = 0; x < lattice->lx; ++x ){
		for( int y = 0; y < lattice->ly; ++y ){
			fields0 = get_fields(lattice,x%lattice->lx,y%lattice->ly);
			fields1 = get_fields(lattice,(x + 1)%lattice->lx,y);
			fields2 = get_fields(lattice,x,(y + 1)%lattice->ly);
			fields3 = get_fields(lattice,(x + lattice->lx - 1)%lattice->lx,y);
			fields4 = get_fields(lattice,x,(y + lattice->ly - 1)%lattice->ly);
			fields0->B[X] = ZERO;
			fields0->B[Y] = ZERO;
			fields0->B[Z] = 10.f;
			if( x == 0 && y == 0 ){
				fields0->M[X] = 1.f;  
				fields0->M[Y] = -1.f; 
				fields0->M[Z] = 1.f;  
				fields1->M[X] = -1.f;  
				fields1->M[Y] = 1.f; 
				fields1->M[Z] = -1.f;  
				fields2->M[X] = 1.f;  
				fields2->M[Y] = 1.f; 
				fields2->M[Z] = 1.f;  
				fields3->M[X] = -1.f;  
				fields3->M[Y] = -1.f; 
				fields3->M[Z] = -1.f;  
				fields4->M[X] = 1.f;  
				fields4->M[Y] = 1.f; 
				fields4->M[Z] = -1.f;  
			}
		}
	}
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
void simulate(Lattice2d* lattice, double t0, double dt, double tf)
{
	Fields  *fields;
	int    x,y;
	double t,h;
	double Mx,My,Mz,M2;
	double s[4][3],s1[4][3],s2[4][3],s3[4][3],s4[4][3]; 
	char   filename[100];
	FILE   *fp=NULL;
	t = t0; h = dt;

	while(t <= tf){
		char filename[100];
		//sprintf(filename,"Field_Configuration_Data_%lf.txt",t);
		sprintf(filename,"Field_Configuration_Data_%lf.csv",t);
		fp = fopen(filename,"w");
		fprintf(fp,"t,x,y,Mx,My,Mz,Bx,By,Bz,M2");
		for( int x = 0; x < lattice->lx; ++x ){
			for( int y = 0; y < lattice->ly; ++y ){
				fields = get_fields(lattice,x%lattice->lx,y%lattice->ly);
				s[SL1][X] = h*torque(lattice,1,x,y,0.f,0.f,0.f);
				s[SL1][Y] = h*torque(lattice,2,x,y,0.f,0.f,0.f);
				s[SL1][Z] = h*torque(lattice,3,x,y,0.f,0.f,0.f);
				s[SL2][X] = h*torque(lattice,1,x,y,s[SL1][X]/2.0,s[SL1][Y]/2.0,s[SL1][Z]/2.0);
				s[SL2][Y] = h*torque(lattice,2,x,y,s[SL1][X]/2.0,s[SL1][Y]/2.0,s[SL1][Z]/2.0);
				s[SL2][Z] = h*torque(lattice,3,x,y,s[SL1][X]/2.0,s[SL1][Y]/2.0,s[SL1][Z]/2.0);
				s[SL3][X] = h*torque(lattice,1,x,y,s[SL2][X]/2.0,s[SL2][Y]/2.0,s[SL2][Z]/2.0);
				s[SL3][Y] = h*torque(lattice,2,x,y,s[SL2][X]/2.0,s[SL2][Y]/2.0,s[SL2][Z]/2.0);
				s[SL3][Z] = h*torque(lattice,3,x,y,s[SL2][X]/2.0,s[SL2][Y]/2.0,s[SL2][Z]/2.0);
				s[SL4][X] = h*torque(lattice,1,x,y,s[SL3][X],s[SL3][Y],s[SL3][Z]);
				s[SL4][Y] = h*torque(lattice,2,x,y,s[SL3][X],s[SL3][Y],s[SL3][Z]);
				s[SL4][Z] = h*torque(lattice,3,x,y,s[SL3][X],s[SL3][Y],s[SL3][Z]);
				t = t0 + h;
				Mx = fields->M[X] + (s[SL1][X] + 2.0*(s[SL2][X] + s[SL3][X]) + s[SL4][X])/6.0;
				My = fields->M[Y] + (s[SL1][Y] + 2.0*(s[SL2][Y] + s[SL3][Y]) + s[SL4][Y])/6.0;
				Mz = fields->M[Z] + (s[SL1][Z] + 2.0*(s[SL2][Z] + s[SL3][Z]) + s[SL4][Z])/6.0;
				fields->M[X] = Mx;
				fields->M[Y] = My;
				fields->M[Z] = Mz;
				M2 = Magnetization2(Mx,My,Mz);
				//fprintf(fp,"%lf\t%d\t%d\t%lf\t%lf\t%lf\t%10.10lf\t%lf\t%lf\t%lf\n",
				//fprintf(fp,"%lf %d %d %lf %lf %lf %lf %lf %lf %lf\n",
				fprintf(fp,"\n%lf,%d,%d,%lf,%lf,%lf,%lf,%lf,%lf,%lf",
						t0,x%lattice->lx,y%lattice->ly,
						fields->M[X],fields->M[Y],fields->M[Z],
						fields->B[X],fields->B[Y],fields->B[Z],M2);
			}
		}
		t0 = t;   
	}
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
void clean_lattice( Lattice2d* lattice )
{
	assert( lattice != NULL );
	bzero( lattice->fields, sizeof(Fields)*lattice->lx*lattice->ly );
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
void create_lattice( Lattice2d* lattice, const int x , const int y)
{
	assert( x > 0 && y > 0 );
	lattice->lx = x ; lattice->ly = y; 
	lattice->fields = (Fields*) malloc( sizeof(Fields) * x * y );
	clean_lattice(lattice);
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
void destroy_lattice( Lattice2d* lattice )
{
	assert( lattice != 0 );
	free( lattice->fields );
	lattice->fields = 0;
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
inline int linear_index( Lattice2d const* lattice, const unsigned int x, const unsigned int y)
{
	/* Modify this code for different geometric access */
	assert( lattice != NULL && lattice->lx > x && lattice->ly > y );
	return ( x * lattice->ly + y );
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
inline Fields* get_fields( Lattice2d* lattice, const unsigned int x, const unsigned int y )
{
	return &lattice->fields[ linear_index( lattice, x, y ) ];
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
inline Fields const* get_fields_readonly( Lattice2d const* lattice, const unsigned int x, const unsigned int y )
{
	return &lattice->fields[ linear_index( lattice, x, y ) ];
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
void copy_fields( Fields const* src , Fields *dst )
{
	assert( src != 0 && dst != 0 );
	memcpy( dst , src , sizeof( Fields ) );
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
void copy_from_lattice( Lattice2d const* lattice, Fields* dst, unsigned int x , unsigned int y )
{
	copy_fields( get_fields_readonly( lattice, x, y ) , dst );
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
void copy_to_lattice( Lattice2d* lattice, Fields const* src, unsigned int x , unsigned int y )
{
	copy_fields( src , get_fields( lattice, x, y ) );
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
double torque(Lattice2d* lattice, unsigned short int component, int x, int y, double rk4X, double rk4Y, double rk4Z)
{
	assert( lattice != NULL );
	double S0[3], dHdS_JM[3],dHdS_DM[3],dHdS[3],Be[3];
	double tau1[3],tau2[3];
	Fields  *fields0, *fields1, *fields2, *fields3, *fields4;

	fields0 = get_fields(lattice,x,y);
	fields1 = get_fields(lattice,(x + 1)%lattice->lx,y);
	fields2 = get_fields(lattice,x,(y + 1)%lattice->ly);
	fields3 = get_fields(lattice,(x + lattice->lx - 1)%lattice->lx,y);
	fields4 = get_fields(lattice,x,(y + lattice->ly - 1)%lattice->ly);

	S0[X] = fields0->M[X] + rk4X;
	S0[Y] = fields0->M[Y] + rk4Y;
	S0[Z] = fields0->M[Z] + rk4Z;

	Be[X] = fields0->B[X];
	Be[Y] = fields0->B[Y];
	Be[Z] = fields0->B[Z];

	dHdS_JM[X] = (fields1->M[X] + fields2->M[X]) + (fields3->M[X] + fields4->M[X]);
	dHdS_JM[Y] = (fields1->M[Y] + fields2->M[Y]) + (fields3->M[Y] + fields4->M[Y]);
	dHdS_JM[Z] = (fields1->M[Z] + fields2->M[Z]) + (fields3->M[Z] + fields4->M[Z]);
	dHdS_DM[X] = (fields1->M[Y] + fields2->M[Y]) - (fields1->M[Z] + fields2->M[Z]) + (fields3->M[Y] + fields4->M[Y]) - (fields3->M[Z] + fields4->M[Z]);
	dHdS_DM[Y] = (fields1->M[Z] + fields2->M[Z]) - (fields1->M[X] + fields2->M[X]) + (fields3->M[Z] + fields4->M[Z]) - (fields3->M[X] + fields4->M[X]); 
	dHdS_DM[Z] = (fields1->M[X] + fields2->M[X]) - (fields1->M[Y] + fields2->M[Y]) + (fields3->M[X] + fields4->M[X]) - (fields3->M[Y] + fields4->M[Y]); 

	dHdS[X] = JM*dHdS_JM[X] + DM*dHdS_DM[X] + Be[X];
	dHdS[Y] = JM*dHdS_JM[Y] + DM*dHdS_DM[Y] + Be[Y];
	dHdS[Z] = JM*dHdS_JM[Z] + DM*dHdS_DM[Z] + Be[Z];

	tau1[X] = cross(1,S0[X],S0[Y],S0[Z],dHdS[X],dHdS[Y],dHdS[Z]);
	tau1[Y] = cross(2,S0[X],S0[Y],S0[Z],dHdS[X],dHdS[Y],dHdS[Z]);
	tau1[Z] = cross(3,S0[X],S0[Y],S0[Z],dHdS[X],dHdS[Y],dHdS[Z]);
	tau2[X] = cross(1,S0[X],S0[Y],S0[Z],tau1[X],tau1[Y],tau1[Z]);
	tau2[Y] = cross(2,S0[X],S0[Y],S0[Z],tau1[X],tau1[Y],tau1[Z]);
	tau2[Z] = cross(3,S0[X],S0[Y],S0[Z],tau1[X],tau1[Y],tau1[Z]);

	switch( component ){
		case 1:
			{
				return (-GAMMA*tau1[X] - ALPHA*tau2[X]);
				break;
			}
		case 2:
			{
				return (-GAMMA*tau1[Y] - ALPHA*tau2[Y]);
				break;
			}
		case 3:
			{
				return (-GAMMA*tau1[Z] - ALPHA*tau2[Z]);
				break;
			}
	}

}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
double print_state(Lattice2d* lattice)
{
	assert( lattice != NULL );
	for( int x = 0; x < lattice->lx; ++x ){
		for( int y = 0; y < lattice->ly; ++y ){
			Fields* fields = get_fields(lattice,x,y);
			printf( "r(%d,%d) \t Sx: %10.10lf \t Sy: %10.10lf \t Sz: %10.10lf \t |M|: %10.10lf\n",
					x,y,fields->M[X],fields->M[Y],fields->M[Z], 
					SQRT(SQUARE(fields->M[X]) + SQUARE(fields->M[Z]) + SQUARE(fields->M[Z]) ) );
		}
	}
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
double cross(unsigned short int flag, double Px, double Py, double Pz, double Qx, double Qy, double Qz)
{
	switch( flag ){
		case 1:
			{
				return (Py*Qz - Pz*Qy);
				break;
			}
		case 2:
			{
				return (Pz*Qx - Px*Qz);
				break;
			}
		case 3:
			{
				return (Px*Qy - Py*Qx);
				break;
			}
	}

}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/
double Magnetization2(double Mx, double My, double Mz)
{
	return( LENGTH(Mx,My,Mz) );
}
/*---------------------------------------------------------------------------------------------------------------------------------------------*/


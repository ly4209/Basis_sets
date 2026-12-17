#include<string>
#include"myheader.h"
#include<cmath>
#include"shared.h"
using namespace std;

//extern int nels;

struct evector vecsum(struct evector A,struct evector B)
{
	struct evector v;
	v.x=A.x+B.x;
	v.y=A.y+B.y;
	v.z=A.z+B.z;
	return v;
}

struct evector vecsub(struct evector A,struct evector B)
{
	struct evector v;
	v.x=A.x-B.x;
	v.y=A.y-B.y;
	v.z=A.z-B.z;
	return v;
}

double vecsize(struct evector A)
{
	double v;
	v=sqrt(pow(A.x,2)+pow(A.y,2)+pow(A.z,2));
	return v;
}

struct evector vecscale(double A, struct evector B)
{
	struct evector v;
	v.x=A*B.x;
	v.y=A*B.y;
	v.z=A*B.z;
	return v;
}

double dotprod(struct evector A,struct evector B)
{
	double v;
	v=(A.x*B.x+A.y*B.y+A.z*B.z);
	return v;
}

void shift(struct evector &A,struct evector B)
{
		A.x=B.x;
	    A.y=B.y;
	    A.z=B.z;
		A.label=B.label;
		A.spin=B.spin;
		return;
}

int judge(struct evector A,struct evector B)
{
	if(A.x==B.x&&A.y==B.y&&A.z==B.z) return 0;
	else return 1;
}

void replace(struct evector &A,int m,double v)
{
	switch(m)
	{
	case 0:A.x=v;
		   return;//if(i==0)A.x=v;
	case 1:A.y=v;
		   return;//else if(i==1)A.y=v;
	case 2:A.z=v;
		   return;//else if(i==2)A.z=v;
	}
	//else cerr<<"This is not a 3 dimension phase"<<endl;
}

void swap2electrons(struct evector &A,struct evector &B)
{
	struct evector swap;
	shift(swap,A);
	shift(A,B);
	shift(B,swap);
}

void setzero(struct evector &A)
{
	A.x=0.0;
	A.y=0.0;
	A.z=0.0;
}

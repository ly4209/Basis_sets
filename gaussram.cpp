#include<cmath>
#include<cstdlib>
#include<cstdio>
#include<iostream>
#include"ele_gen.h"
#include"gaussram.h"
#include"myheader.h"

using namespace std;

double gaussrand(double e,double nu)
{
	double xt,x;
	double u1,u2;
	static int phase=0;
	static double v1,v2,s;
	if(phase==0)
	{
		do
		{
			u1=ran1(seed);
			u2=ran1(seed);
			v1=2*u1-1;
			v2=2*u2-1;
			s=v1*v1+v2*v2;
		}while(s>=1||s==0);
		x=v1*sqrt(-2*log(s)/s);
	}
	else x=v2*sqrt(-2*log(s)/s);
	phase=1-phase;
	xt=nu*x+e;
	return xt;
}

void xtconfig(struct evector A,struct evector &B,double gap)
{
	B.x=gaussrand(A.x,gap);
	B.y=gaussrand(A.y,gap);
	B.z=gaussrand(A.z,gap);
	B.label=A.label;
	B.spin=A.spin;
	return;
}

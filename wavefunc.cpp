#include<cstdio>
#include<iostream>
#include<cstdlib>
#include<cmath>
#include"myheader.h"
#include"determinant.h"
#include"wavefunc.h"
using namespace std;

double wavefunc(double *pw)
{
	int i;
	double wavefn;
	for(i=0;i<nels;i++)
	{
		configextra[i].x=pw[i*3];
		configextra[i].y=pw[i*3+1];
		configextra[i].z=pw[i*3+2];
	}
	wavefn=doofus(configextra);
	wavefn=1.0/pow(wavefn,2.0);
	return wavefn;
}



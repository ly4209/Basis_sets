#include<iostream>
#include<cstdio>
#include<cstdlib>
#include<string>
#include"nrutil.h"
using namespace std;

float *vector(long nl,long nh)
{
	float *v;
	v=new float[(unsigned int)(nh-nl+1)];
	if(!v)cerr<<"allocation failure in vector()";
	return v;
}

int *ivector(long nl,long nh)
{
	int *v;
	v=new int[(unsigned int)(nh-nl+1)];
	if(!v)cerr<<"allocation failure in ivector()";
	return v;
}

unsigned char *cvector(long nl,long nh)
{
	unsigned char *v;
	v=new unsigned char[(unsigned int)(nh-nl+1)];
	if(!v)cerr<<"allocation failure in cvector()";
	return v;
}

unsigned long *lvector(long nl,long nh)
{
	unsigned long *v;
	v=new unsigned long[(unsigned int)(nh-nl+1)];
	if(!v)cerr<<"allocation failure in lvector()";
	return v;
}

double *dvector(long nl,long nh)
{
	double *v;
	v=new double[(unsigned int)(nh-nl+1)];
	if(!v)cerr<<"allocation failure in dvector()";
	return v;
}

float **matrix(long nrl,long nrh,long ncl,long nch)
{
	long i,nrow=nrh-nrl+1,ncol=nch-ncl+1;
	unsigned int a,b;
	a=(unsigned int)(nrow);
	b=(unsigned int)(ncol);
	float **m;
	m=new float*[a];
    if(!m)cerr<<"allocation failure 1 in matrix()";

    for(i=0;i<nrow;i++)
	{
		m[i]=new float[b];
		if(!m[i])cerr<<"allocation failure 2 in matrix() in "<<i<<" row";
	}
	return m;
}

double **dmatrix(long nrl,long nrh,long ncl,long nch)
{
	long i,nrow=nrh-nrl+1,ncol=nch-ncl+1;
	double **m;
	m=new double*[(unsigned int)(nrow)];
    if(!m)cerr<<"allocation failure 1 in matrix()";
	for(i=0;i<nrow;i++)
	{
		m[i]=new double[(unsigned int)(ncol)];
		if(!m[i])cerr<<"allocation failure 2 in matrix() in "<<i<<" row";
	}

	return m;
}

int **imatrix(long nrl,long nrh,long ncl,long nch)
{
	long i,nrow=nrh-nrl+1,ncol=nch-ncl+1;
	int **m;
	m=new int*[(unsigned int)(nrow)];
    if(!m)cerr<<"allocation failure 1 in matrix()";
	for(i=0;i<nrow;i++)
	{
		m[i]=new int[(unsigned int)(ncol)];
        if(!m[i])cerr<<"allocation failure 2 inmatrix() in "<<i<<" row";
	}

	return m;
}

float ***f3rensor(long nrl,long nrh,long ncl,long nch,long ndl,long ndh)
{
	long i,j;
	long nrow=nrh-nrl+1,ncol=nch-ncl+1,ndep=ndh-ndl+1;
	float ***t;
	t=new float**[nrow];
	if(!t)cerr<<"allocation failure 1 in f3tensor()";
    for(i=0;i<nrow;i++)
	{
		t[i]=new float*[ncol];
		if(!t[i])cerr<<"allocation failure 2 in f3tensor() in "<<i<<" row";
	}
	for(i=0;i<nrow;i++)
	{
		for(j=0;j<ncol;j++)
		{
			t[i][j]=new float[ndep];
			if(!t[i][j])cerr<<"allocation failure 3 in f3tensor() in "<<i<<"row and "<<j<<" col";
		}
	}

	return t;
}

void free_vector(float *v)
{
	delete []v;
}

void free_ivector(int *v)
{
	delete []v;
}

void free_cvector(unsigned char *v)
{
	delete []v;
}

void free_lvector(unsigned long *v)
{
	delete []v;
}

void free_dvector(double *v)
{
	delete []v;
}

void free_matrix(float **m,long nrl,long nrh,long ncl,long nch)
{
	long nrow=nrh-nrl+1;
	int i;
	for(i=0;i<nrow;i++){delete []m[i];}
	delete []m ;
}

void free_dmatrix(double **m,long nrl,long nrh,long ncl,long nch)
{
	for(int i=0;i<nrh-nrl+1;i++){delete []m[i];}
	delete []m;
}

void free_imatrix(int **m,long nrl,long nrh,long ncl,long nch)
{
	for(int i=0;i<nrh-nrl+1;i++){delete []m[i];}
	delete []m;
}

void free_submatrix(float **b,long nrl,long nrh,long ncl,long nch)
{
	for(int i=0;i<nrh-nrl+1;i++){delete []b[i];}
	delete []b;
}

void free_f3tensor(float ***t,long nrl,long nrh,long ncl,long nch,long ndl,long ndh)
{
	int i,j;
	for(i=0;i<nrh-nrl+1;i++)
	{
		for(j=0;j<nch-ncl+1;j++){delete []t[i][j];}
	}
	for(i=0;i<nrh-nrl+1;i++){delete []t[i];}
	delete []t;
}


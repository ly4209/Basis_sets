#include<iostream>
#include<fstream>
#include<string>
#include<cmath>
#include<string>
#include"shared.h"
#include"determinant.h"
#include"permutation.h"
#include"Voronoi.h"
#include"myheader.h"

using namespace std;

void sort(int n, double *ra, int **rb,int nv)
{
	int l,ir,i,j,k;
	double rra;
	int *rrb;
	rrb=new int[nv];
	l=n/2+1;
	ir=n;
	do
	{
		if(l>1)
		{
			l=l-1;
			rra=ra[l-1];
			for(k=0;k<nv;k++) rrb[k]=rb[l-1][k];
		}
		else
		{
			rra=ra[ir-1];
			for(k=0;k<nv;k++) rrb[k]=rb[ir-1][k];
			ra[ir-1]=ra[l-1];
			for(k=0;k<nv;k++) rb[ir-1][k]=rb[l-1][k];
			ir=ir-1;
			if(ir==0)
			{
				ra[0]=rra;
				for(k=0;k<nv;k++) rb[0][k]=rrb[k];
				delete []rrb; rrb=NULL;
				return;
			}
		}
		i=l;
		j=l+1;
		while(j<=ir)
		{
			if(j<=ir)
			{
				if(j<ir)
				{
					if(ra[j-1]<ra[j]) j=j+1;
				}
				if(rra<ra[j-1])
				{
					ra[i-1]=ra[j-1];
					for(k=0;k<nv;k++) rb[i-1][k]=rb[j-1][k];
					i=j;
					j=j+j;
				}
				else
				{
					j=ir+1;
				}
			}
		}
		ra[i-1]=rra;
		for(k=0;k<nv;k++) rb[i-1][k]=rrb[k];
	}while(l);
}

double distance(struct evector *perm,struct evector *valence,int begin,int end)
{
	double v=0;
	int i;
	for(i=begin;i<end;i++)
		v=v+pow(vecsize(vecsub(perm[i],valence[i])),2);
	return sqrt(v);
}

void genV(struct evector *R, int **alpha, int **beta)
{
	int a,b;
	int i,j,k;
	int na=0,nb=0;
	int *all,*bel;
	struct evector *interval;
	interval=new evector[nels];
	all=new int[n_alpha];
	bel=new int[n_beta];
	for(i=0;i<fa;i++) { all[na]=R[i].label; na++;}
	for(i=n_alpha;i<n_alpha+fb;i++) { bel[nb]=R[i].label; nb++;}
	a=0;b=0;

	if(fc=='y') for(i=n_alpha-2;i<n_alpha;i++) shift(interval[i],R[i]);
	for(i=n_alpha;i<nels;i++) shift(interval[i],R[i]);
	recursion(interval,all,alpha,0,fa,a,1);
	cout<<"There are "<<a<<" alpha permutations."<<endl;
	cout<<"end of alpha permutation"<<endl;

	if(fc=='y') for(i=n_alpha+fb;i<nels;i++) shift(interval[i],R[i]);
	for(i=0;i<n_alpha;i++) shift(interval[i],R[i]);
	recursion(interval,bel,beta,0,fb,b,2);
	cout<<"There are "<<b<<" beta permutations."<<endl;
	cout<<"end of beta permutation"<<endl;
	delete []all; all=NULL;
	delete []bel; bel=NULL;
	delete []interval; interval=NULL;
	return;
}

void updateV(struct evector *R, int npal, int npbe, double *dista,double *distb)
{
	int i,j,k;
	struct evector *interval;
	interval=new evector[nels];
	if(npal>0)
	{
		for(j=0;j<npal;j++)
		{
			for(i=0;i<fa;i++)
				shift(interval[i],R[permalpha[j][i]]);
			dista[j]=distance(interval,R,0,fa);
		}
	}
	sort(npal,dista,permalpha,fa);
	if(npbe>0)
	{
		for(j=0;j<npbe;j++)
		{
			for(i=0;i<fb;i++)
				shift(interval[i+n_alpha],R[permbeta[j][i]]);
			distb[j]=distance(interval,R,n_alpha,n_alpha+fb);
		}
	}
	sort(npbe,distb,permbeta,fb);
	delete []interval; interval=NULL;
	return;
}





	


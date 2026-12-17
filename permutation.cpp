#include<iostream>
#include<cmath>
#include<cstdio>
#include"shared.h"
#include"determinant.h"
#include"permutation.h"
#include"myheader.h"

using namespace std;

int binarysearch(struct evector *array, int n,int value)
{
	int left=0;
	int right=n-1;
	while(left<=right)
	{
		int middle=left+((right-left)>>1);
		if(array[middle].label>value)
			right=middle-1;
		else if(array[middle].label<value)
			left=middle+1;
		else return middle;
	}
	return -1;
}


void recursion(struct evector *configtemp,int *R, int **result, int start, int end, int &j, int sign)
{
	int i;
	int in1,in2;
	if(start>=end)
	{
		if(sign==1) 
		  for(i=0;i<fa;i++) shift(configtemp[i],configmax[R[i]]);
		if(sign==2) 
		  for(i=0;i<fb;i++) shift(configtemp[i+n_alpha],configmax[R[i]]);
		if(doofus(configtemp)>=0.0) 
		{
			for(i=0;i<end;i++)
				result[j][i]=R[i];
			j=j+1;		
		}
	}
	else
	{
		for(i=start;i<end;i++)
		{
			if(j==facalpha&&sign==1) break;
			else if(j==facbeta&&sign==2) break;
			swap(R[start],R[i]);
			recursion(configtemp,R,result,start+1,end,j,sign);
			swap(R[start],R[i]);
			
		}
	}
	return;
}

int dictionary(int *R,struct evector *O, struct evector **result, int start, int number, int &j,int total,int sign)
{
	if(number==1) { cout<<number<<endl; j++; return 1;}
	int i,k;
	while(1)
	{
		switch(sign)
		{
		case 1:
			for(i=start;i<number;i++) 
			{
				for(k=start;k<number;k++)
					if(O[k].label==R[i]) 
						shift(result[j][i],O[k]);
			}
		case 2:
			for(i=start;i<number;i++) 
			{
				for(k=start;k<number;k++)
					if(O[k+n_alpha].label==R[i]) 
						shift(result[j][i+n_alpha],O[k+n_alpha]);			
			}
		}
		if(doofus(result[j])>=0.0) j=j+1;
		if(j>=total/2) break;
		for(i=number-2;i>=start;i--)
		{
			if(R[i]<R[i+1]) break;
			if(i==start) return 1;
		}
		for(k=number-1;k>i;k--) if(R[i]<R[k]) break;
		swap(R[i],R[k]);
		transpose(R,i+1,number-1);
	}
}

void allperm2(struct evector *A,struct evector *B,struct evector **config,int nv,int *loop,int &f,int &j,int judge)
{
	int i,k,it=1;
	int fv,fw;
	for(k=1;k<=nv;k++) it=it*k;
	i=0;
	do
	{
		if(loop[i]!=-1)
		{
			fv=loop[i];
			subgroup(loop,i,nv);
			shift(A[f],B[i]);
			fw=f;
			f=f+1;
			if(f==nv)
			{
				if(judge==1) for(k=0;k<nv;k++) shift(config[j][k],A[k]);
				else if(judge==2) for(k=0;k<nv;k++) shift(config[j][k+n_alpha],A[k]);
				if(doofus(config[j])>=0.0) 
				{ if(j==it/2) break; else j=j+1; }
			}
			else allperm2(A,B,config,nv,loop,f,j,judge);
			f=fw;
			loop[i]=fv;
		}
		i++;
	}while(i<nv);
}

void subgroup(int *A,int ncut,int n)
{
	int i,j;
	for(i=0;i<n;i++)
	{
		if(A[i]==ncut) A[i]=-1;
	}
}

void swap(int &a, int &b)
{
	int i;
	i=a;
	a=b;
	b=i;
	return;
}

void transpose(int *R, int start, int end)
{
	int i,k;
	for(i=start,k=end;k>i;i++,k--) swap(R[i],R[k]);
	return;
}


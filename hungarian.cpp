#include<string>
#include<cmath>
#include<iostream>
#include<iomanip>
#include"hungarian.h"
#include"myheader.h"
#include"shared.h"
#include"determinant.h"
using namespace std;

bool hungarian_appro(struct evector *home,struct evector *target,int start,int end)
{
	int i,j,count=0;
	int n=end-start;
	double **hm;
	double min=1000.0;
	hm=new double*[n];
	for(i=0;i<n;i++) hm[i]=new double[n];
	for(i=start;i<end;i++)
		for(j=start;j<end;j++)
			hm[i][j]=pow(home[j].x-target[i].x,2)+pow(home[j].y-target[i].y,2)+pow(home[j].z-target[i].z,2);
	for(i=0;i<n;i++)
		for(j=0;j<n;j++)
		{
			if(hm[i][i]>hm[i][j]) break;
			else count++;
		}
	for(i=0;i<n;i++) delete []hm[i];
	delete []hm; hm=NULL;
	if(count==n*n) return 1;
	else return 0;
}

bool advanced_H(struct evector *home, struct evector *target,int start,int end)
{
	int i,j;
	int **X;
	int l,k,m,cc,kk;
	int n=end-start;
	int in=n;
	X=new int*[n];
	for(i=0;i<n;i++) X[i]=new int[n];
	double **hm,max;
	hm=new double*[n];
	for(i=0;i<n;i++) hm[i]=new double[n];
	for(i=start;i<end;i++)
		for(j=start;j<end;j++)
		{hm[i-start][j-start]=pow(home[j].x-target[i].x,2)+pow(home[j].y-target[i].y,2)+pow(home[j].z-target[i].z,2);
		if(hm[i-start][j-start]==0)
			{
				X[i-start][j-start]=1;
				for(k=0;k<n;k++)
				{   if(k!=i-start) X[k][j-start]=0;
					if(k!=j-start) X[i-start][k]=0;
				}
			}
			else X[i-start][j-start]=1;
		}
	do
	{
		max=0.0;
		for(i=0;i<n;i++)
		{
			for(k=0;k<n;k++)
				for(m=0;m<n;m++)
				{
					if(k!=m&&X[i][k]!=0&&X[i][m]!=0)
						if(max<(hm[i][k]-hm[i][m])*hm[i][k])
						{ max=(hm[i][k]-hm[i][m])*hm[i][k]; 
						  l=i; cc=m; kk=k;
						}
				}
		}
		if((hm[l][kk]-hm[l][l])*hm[l][kk]>=max) cc=l;
		else if((hm[cc][kk]-hm[cc][cc])*hm[cc][kk]>=max) l=cc;
		else break;
		for(i=0;i<n;i++)
			if(i!=cc) X[l][i]=0;
		for(j=0;j<n;j++)
			if(j!=l) X[j][cc]=0;
		in--;
	}while(in>1);
	for(i=0;i<n;i++){ delete []X[i]; delete []hm[i]; }
	delete []X; delete []hm;
	X=NULL; hm=NULL;
	if(in==1) return 1;
	else return 0;
}


bool hungarian(struct evector *home,struct evector *target,int start,int end)
{
	int i,j,count=0;
	int n=end-start;
	double **hm;
	double min=1000.0;
	hm=new double*[n];
	for(i=0;i<n;i++) hm[i]=new double[n];
	int *urr,*cc;
	urr=new int[n]; cc=new int[n];
	struct evector *interval;
	interval=new evector[nels];
	for(i=0;i<nels;i++) shift(interval[i],target[i]);
	for(i=start;i<end;i++)
		for(j=start;j<end;j++)
			hm[i-start][j-start]=pow(vecsize(vecsub(interval[i],home[j])),2);
	hun(hm,n,urr,cc);
	if(checkzero(hm,n))
	{ delete []hm; delete []urr; delete []cc; 
	  hm=NULL; urr=NULL; cc=NULL;
	  delete []interval;
	  return 1; }
	else 
	{ 
		costmatrix(hm,n,start,end,interval);
		while(doofus(interval)<0.0)
		{
			cout<<doofus(interval)<<endl;
			hun(hm,n,urr,cc);
			if(checkzero(hm,n)) 
			{ delete []hm; delete []urr; delete []cc; 
			  hm=NULL; urr=NULL; cc=NULL;
			  delete []interval;
			  return 1; }
			for(i=start;i<end;i++) shift(interval[i],target[i]);
			costmatrix(hm,n,start,end,interval);
		}
		delete []hm; delete []urr; delete []cc; 
		delete []interval;
		hm=NULL; urr=NULL; cc=NULL;
		return 0; 
	}
}


void hun(double **hm,int n,int *urr,int *cc)
{
	int i,j,count;
	double min;
	count=0;
	for(i=0;i<n;i++)
	{
		min=10000.0;
		for(j=0;j<n;j++) if(hm[i][j]<=min) min=hm[i][j];
		for(j=0;j<n;j++) hm[i][j]=hm[i][j]-min;
	}
	for(i=0;i<n;i++)
	{
		min=10000.0;
		for(j=0;j<n;j++) if(hm[j][i]<=min) min=hm[j][i];
		for(j=0;j<n;j++) hm[j][i]=hm[j][i]-min;
	}
	for(i=0;i<n;i++){ urr[i]=i; cc[i]=i; }
	findzero(hm,n,urr,cc,count);
	while(count<n)
	{
		count=0;
		min=10000.0;
		for(i=0;i<n;i++)
			for(j=0;j<n;j++)
				if(urr[i]!=-1&&cc[j]!=-1)
					if(hm[i][j]<=min) min=hm[i][j];
		for(i=0;i<n;i++)
			for(j=0;j<n;j++)
			{ if(urr[i]!=-1) hm[i][j]=hm[i][j]-min;
			  if(cc[j]==-1) hm[i][j]=hm[i][j]+min;
			}
		for(i=0;i<n;i++)
		{ urr[i]=i; cc[i]=i; }
		findzero(hm,n,urr,cc,count);
	}
	return;
}


void findzero(double **m, int dim, int *urr, int *cc, int &li)
{
	int i,j,nr,nc,*countr,*countc;
	int maxr=0,maxc=0,r,c;
	double inter;
	countr=new int[dim]; countc=new int[dim];
	nr=0; nc=0;
	for(i=0;i<dim;i++)
	{
		if(urr[i]!=-1)
		{
			countr[i]=0;
			for(j=0;j<dim;j++)
				if(m[i][j]==0&&cc[j]!=-1) countr[i]++;
			if(countr[i]>maxr){ maxr=countr[i];r=i; }
		}
	}
	for(i=0;i<dim;i++) if(countr[i]==maxr) nr++;
	for(i=0;i<dim;i++)
	{
		if(cc[i]!=-1)
		{
			countc[i]=0;
			for(j=0;j<dim;j++)
				if(m[j][i]==0&&urr[j]!=-1) countc[i]++;
			if(countc[i]>maxc){ maxc=countc[i];c=i; }
		}
	}
	for(i=0;i<dim;i++) if(countc[i]==maxc) nc++;

	if(maxr==0&&maxc==0)
	{ delete []countr; delete []countc;
	  countr=NULL; countc=NULL; 
	  return; 
	}
	else if(maxr>maxc){ urr[r]=-1; li++; }
	else if(maxr==maxc&&maxr>1)
	{ if(nr>nc){ urr[r]=-1; li++; }
	  else if(nr==nc)
	  { 
		  int r1,c1;
		  r1=li;c1=li;
		  int *inu,*inc;
		  inu=new int[dim]; inc=new int[dim];
		  for(i=0;i<dim;i++) {inu[i]=urr[i]; inc[i]=cc[i];}
		  inu[r]=-1;
		  findzero(m,dim,inu,inc,r1);
		  for(i=0;i<dim;i++) {inu[i]=urr[i]; inc[i]=cc[i];}
		  inc[c]=-1;
		  findzero(m,dim,inu,inc,c1);
		  delete []inu; delete []inc;
		  if(r1<=c1){ urr[r]=-1; li++;}
		  else { cc[c]=-1; li++; }
	  }
	  else { cc[c]=-1; li++; }
	}
	else { cc[c]=-1;li++; }
	findzero(m,dim,urr,cc,li);
	delete []countr; delete []countc;
	countr=NULL; countc=NULL;
	return;
}

bool checkzero(double **m,int dim)
{
	int i;
	for(i=0;i<dim;i++)
		if(m[i][i]!=0.0) return 0;
	return 1;
}

void costmatrix(double **m,int dim,int start,int end,struct evector *target)
{
	int i,j,l,cc;
	int count;
	int **X;
	int in=dim;
	int *row,*column,*label;
	row=new int[dim];
	column=new int[dim];
	label=new int[dim];
	X=new int*[dim];
	struct evector *interval;
	interval=new evector[dim];
	for(i=0;i<dim;i++) X[i]=new int[dim];
	for(i=0;i<dim;i++)
	{ for(j=0;j<dim;j++) X[i][j]=0;
	  row[i]=1; column[i]=1;
	}
	do
	{
		for(i=0;i<dim;i++)
		{
			count=0;
			for(j=0;j<dim;j++)
				if(m[i][j]==0&&row[i]!=0&&column[j]!=0) count++;
			if(count==1) 
			{
				for(j=0;j<dim;j++)
					if(m[i][j]==0&&row[i]!=0&&column[j]!=0)
					{ X[i][j]=1; label[i]=j; column[j]=0; break;}
				row[i]=0;
				in--;
				break;
			}
		}
	}while(in>0);
	for(i=0;i<dim;i++)
	{
		shift(interval[i],target[label[i]+start]);
		//if(label[i]!=i) m[i][label[i]]+=100.0;
	}
	for(i=start;i<end;i++)
		shift(target[i],interval[i-start]);
	for(i=0;i<dim;i++) delete []X[i];
	delete []X;
	delete []row; delete []column;
	delete []label;
	delete []interval;
	return;
}
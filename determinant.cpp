#include<cstdio>
#include<cstdlib>
#include<cmath>
#include<fstream>
#include<iostream>
#include"nrutil.h"
#include"myheader.h"
#include"read_gamess.h"
#include"chi.h"
#include"determinant.h"
#include"shared.h"
#include"setmconf.h"
#define TINY 1.0e-20;
using namespace std;

double doofus(struct evector *R)
{
	int h,i,j,k=-2,corr;
	int *detindex, conf;
	//int **civeca, **civecb;
	double psi=0.0, R12;
	double deta=1.0,detb=1.0, b=1.0;
	double **S_alpha, **S_beta;

	S_alpha=dmatrix(1,n_alpha,1,n_alpha);
	S_beta=dmatrix(1,n_beta,1,n_beta);
	
	/*nconf=1;
	//ci=dvector(1,nconf);
	//ci[0]=1.0;

	//civeca=imatrix(1,nconf,1,n_alpha);
	//civecb=imatrix(1,nconf,1,n_beta);

	for(h=0;h<n_alpha;h++)
	{
		civeca[0][h]=h;
	}
	for(h=0;h<n_beta;h++)
	{
		civecb[0][h]=h;
	}*/

	for(conf=0;conf<nconf;conf++)
	{
		for(h=0;h<n_alpha;h++)
		{
			for(j=0;j<n_alpha;j++)
			{
				S_alpha[h][j]=phi(civeca[conf][h],R[j]);
			}
		}
		for(h=0;h<n_beta;h++)
		{
			for(j=0;j<n_beta;j++)
			{
				if(mode==1||mode==2) S_beta[h][j]=phi(civecb[conf][h],R[j+n_alpha]);
				if(mode==3)          S_beta[h][j]=phibeta(civecb[conf][h],R[j+n_alpha]); 
			}
		}

        detindex=new int[n_alpha];
		deta=determinant(S_alpha,n_alpha,detindex);
		delete []detindex;

		detindex=new int[n_beta];
		detb=determinant(S_beta,n_beta,detindex);
		delete []detindex;

		psi+=ci[conf]*deta*detb;
	}

	corr=0;
	if(corr==1)
	{
		for(i=0;i<nels;i++)
		{
			for(j=0;j<nels;j++)
			{
				if(i!=j)
				{
					R12=vecsize(vecsub(R[j],R[i]));
					psi*=1-0.05*exp(-1.0*R12);
					
				}
			}
		}
	}
    
	free_dmatrix(S_alpha,1,n_alpha,1,n_alpha);
	free_dmatrix(S_beta,1,n_beta,1,n_beta);
	S_alpha=NULL; S_beta=NULL; 
 
 	//if(theta==90||theta==0) return psi;
  //else return psi*sin(theta/180*3.141592654)+cos(theta/180*3.141592654)*doofus_ground(R);
  return psi;
}

double doofus_ground(struct evector *R)
{
	int h,i,j,k=-2,corr;
	int *detindex;
	double psi=0.0, R12;
	double deta=1.0,detb=1.0, b=1.0;
	double **S_alpha, **S_beta;

	S_alpha=dmatrix(1,n_alpha,1,n_alpha);
	S_beta=dmatrix(1,n_beta,1,n_beta);

		for(h=0;h<n_alpha;h++)
		{
			for(j=0;j<n_alpha;j++)
			{
				S_alpha[h][j]=phi(h,R[j]);
			}
		}
		for(h=0;h<n_beta;h++)
		{
			for(j=0;j<n_beta;j++)
			{
				if(mode==1||mode==2) S_beta[h][j]=phi(h,R[j+n_alpha]);
				if(mode==3)          S_beta[h][j]=phibeta(h,R[j+n_alpha]); 
			}
		}

    detindex=new int[n_alpha];
		deta=determinant(S_alpha,n_alpha,detindex);
		delete []detindex;

		detindex=new int[n_beta];
		detb=determinant(S_beta,n_beta,detindex);
		delete []detindex;

		psi=deta*detb;

	corr=0;
	if(corr==1)
	{
		for(i=0;i<nels;i++)
		{
			for(j=0;j<nels;j++)
			{
				if(i!=j)
				{
					R12=vecsize(vecsub(R[j],R[i]));
					psi*=1-0.05*exp(-1.0*R12);
					
				}
			}
		}
	}
    
	free_dmatrix(S_alpha,1,n_alpha,1,n_alpha);
	free_dmatrix(S_beta,1,n_beta,1,n_beta);
	S_alpha=NULL; S_beta=NULL; 
		
	return psi;
}

double determinant(double **a,int n,int *indx)
{
	int i=0,imax=0,j=0,k=0;
	double big,dum,sum,temp;
	double *vv,d;
	vv=dvector(1,n);
	d=1.0;
	for(i=0;i<n;i++)
	{
		big=0.0;
		for(j=0;j<n;j++)
		{
			temp=fabs(a[i][j]);
			if(temp>big)big=temp;
		}
		if(big==0){cout<<"Singular matrix in routine DETERMINANT"<<endl;}
		vv[i]=1.0/big;
	}

	for(j=0;j<n;j++)
	{
		for(i=0;i<j;i++)
		{
			sum=a[i][j];
			for(k=0;k<i;k++)sum-=a[i][k]*a[k][j];
			a[i][j]=sum;
		}
		big=0.0;
		for(i=j;i<n;i++)
		{
			sum=a[i][j];
			for(k=0;k<j;k++)
				sum-=a[i][k]*a[k][j];
			a[i][j]=sum;
			if((dum=vv[i]*fabs(sum))>=big)
			{
				big=dum;
				imax=i;
			}
		}
		if(j!=imax)
		{
			for(k=0;k<n;k++)
			{
				dum=a[imax][k];
				a[imax][k]=a[j][k];
				a[j][k]=dum;
			}
			d=-(d);
			vv[imax]=vv[j];
		}

		indx[j]=imax;
		if(a[j][j]==0.0)a[j][j]=TINY;
		if(j!=n-1)
		{
			dum=1.0/a[j][j];
			for(i=j+1;i<n;i++)a[i][j]*=dum;
		}
	}
	for(i=0;i<j;i++) d*=a[i][i];

	free_dvector(vv);
	return d;
}

double partialdoofus(struct evector *R,struct evector *old,int spin)
{
   int i;
   struct evector *temp;
   temp=new evector[nels];
   if(spin==1)
   {
      for(i=0;i<n_alpha;i++) shift(temp[i],R[i]);
      for(i=n_alpha;i<nels;i++) shift(temp[i],old[i]);
   }
   else 
   {
      for(i=0;i<n_alpha;i++) shift(temp[i],old[i]);
      for(i=n_alpha;i<nels;i++) shift(temp[i],R[i]);
   } 
   double w=doofus(temp);
   delete []temp; temp=NULL;
   return w;
}

#undef TINY

/*
double determinant(double **a,int n,int *indx)
{
	double **b,*c;
	int pr,d=0,i,j,p,q;
	int r=0;int s=0;
	if(n==2)
	{
		d=(a[0][0]*a[1][1]-a[0][1]*a[1][0]);
	}
	else
	{
		c=new double[n];
		b=new double*[n-1];
		for(i=0;i<n-1;i++) b[i]=new double[n-1];

		for(i=0;i<n;i++) c[i]=a[0][i];

		for(j=0;j<n;j++)
		{
			for(p=0;p<n;p++)
			{
				for(q=0;q<n;q++)
				{
					if(p!=0&&q!=j)
					{
						b[r][s]=a[p][q];
						s=s+1;
						if(s==n-1){r++;s=0;}
					}
				}
			}
		}
		//for(i=0;i<1+j;i++) pr=pow(-1,i);
		c[j]=pow(-1,j)*determinant(b,n-1,indx);
	}
	d=0.0;
	for(i=0;i<n;i++) d=d+(a[0][i]*c[i]);
	return d;
}*/
			

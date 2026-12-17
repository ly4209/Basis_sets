#include<iostream>
#include<fstream>
#include<string>
#include<cmath>
#include"myheader.h"
#include"determinant.h"
#include"chi.h"
#include"shared.h"
#include"derivative.h"
#include"kinetic.h"
using namespace std;

void derivative(struct evector *R,double **maxder,int start,int end)
{
	double delta1=0.001,delta2=0.001;
	//double **maxder;
	double *inider;
    int i,j;
	ofstream fout;

	inider=new double[tnels];

	for(i=0;i<nels;i++)shift(configextra[i],R[i]);
	
	for(i=0;i<nels;i++)
	{
		inider[i*3]=R[i].x;
		inider[i*3+1]=R[i].y;
		inider[i*3+2]=R[i].z;
	}

	for(i=3*start;i<3*end;i++)
	{
		for(j=3*start;j<3*end;j++)
		{
			if(j==i)maxder[i][j]=psidii(inider[i],i,delta1,R);
			else maxder[i][j]=psidij(inider[i],inider[j],i,j,delta1,delta2,R);
		}
	}
	delete []inider;
}

double psidii(double x1,int i,double d,struct evector *R)
{
	double result;
	double in1,in2,in3;
	in3=pow(doofus(R),1);
	
	replace(configextra[i/3],i%3,x1+d);
	in1=pow(doofus(configextra),1);

	replace(configextra[i/3],i%3,x1-d);
	in2=pow(doofus(configextra),1);

	replace(configextra[i/3],i%3,x1);
	result=(in1+in2-2*in3);

	return result/pow(d,2);
}

double psidij(double x1,double x2,int i,int j,double d1,double d2,struct evector *R)
{
	double result;
	double in1,in2,in3,in4,in5;
	in3=pow(doofus(R),1);
    
	replace(configextra[i/3],i%3,x1+d1);
	replace(configextra[j/3],j%3,x2+d2);
	in1=pow(doofus(configextra),1);
	
	replace(configextra[i/3],i%3,x1-d1);
	replace(configextra[j/3],j%3,x2-d2);
	in2=pow(doofus(configextra),1);
    
	replace(configextra[i/3],i%3,x1);
	replace(configextra[j/3],j%3,x2);
	in4=psidii(x1,i,d1,R);
	in5=psidii(x2,j,d2,R);

	result=(in1+in2-2*in3-pow(d1,2)*in4-pow(d2,2)*in5)/(2*d1*d2);
	return result;
}

void gradient(struct evector *R)
{
	double delta=0.001;
	double *result;
	int i,j;
	result=new double[tnels];
	gradientcal(R,result,tnels,1,doofus);
	//gradientoutput(result,tnels);
	delete []result; result=NULL;
}

void gradientcal(struct evector *R,double *res,int dim,int le,double func(struct evector *))
{
	double delta=0.001;
	int i,j;
	struct evector *v1,*v2;
	v1=new evector[dim/3];
	v2=new evector[dim/3];
	for(i=0;i<dim;i++)
	{
		for(j=0;j<dim/3;j++){shift(v1[j],R[j]);shift(v2[j],R[j]);}

		if(i%3==0){v1[i/3].x=R[i/3].x+delta;v2[i/3].x=R[i/3].x-delta;}
		if(i%3==1){v1[i/3].y=R[i/3].y+delta;v2[i/3].y=R[i/3].y-delta;}
		if(i%3==2){v1[i/3].z=R[i/3].z+delta;v2[i/3].z=R[i/3].z-delta;}		
		res[i]=(pow(func(v1),le)-pow(func(v2),le))/(2*delta);
	}
	delete []v1; delete []v2;
	v1=NULL;v2=NULL;
	return;
}

bool steepestdel(struct evector *Rori,struct evector *Rold,struct evector *Rnew,int dim,double func(struct evector *))
{
	int i,j,k;
	double resold=0.0,resnew=0.0;
	double *delR,*delori,*delold,*delnew;
	struct evector *old,*nn;
	delold=new double[dim]; delnew=new double[dim];
	delR=new double[dim];
	delori=new double[dim];
	old=new evector[dim/3];
	nn=new evector[dim/3];
	for(i=0;i<dim/3;i++)
	{ delR[i*3]=Rnew[i].x-Rold[i].x; delR[i*3+1]=Rnew[i].y-Rold[i].y; delR[i*3+2]=Rnew[i].z-Rold[i].z; 
	  delori[i*3]=Rold[i].x-Rori[i].x; delori[i*3+1]=Rold[i].y-Rori[i].y; delori[i*3+2]=Rold[i].z-Rori[i].z;
	  shift(old[i],Rold[i]); shift(nn[i],Rnew[i]);}
	gradientcal(old,delold,dim,2,func);
	gradientcal(nn,delnew,dim,2,func);
	for(i=0;i<dim;i++)
	{
		resold+=delold[i]*delori[i];
		resnew+=delnew[i]*delR[i];
	}
	delete []delR;delete []delold;delete []delnew;
	delete []delori;
	delete []old;delete []nn;
	delR=NULL; delold=NULL; delnew=NULL; delori=NULL; old=NULL; nn=NULL;
	//cout.precision(10);
	//cout<<resold<<"   "<<resnew<<endl;
	if(resold<=0&&resnew<=0) return 1;
	else return 0;
}

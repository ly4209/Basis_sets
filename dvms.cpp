#include<iostream>
#include<fstream>
#include<cmath>
#include<string>
#include"myheader.h"
#include"ele_gen.h"
#include"determinant.h"
#include"shared.h"
#include"wavefunc.h"
#include"gaussram.h"
#include"Voronoi.h"
#include"dvms.h"
#include"permutation.h"
#include"hungarian.h"
#include"output.h"
#include"ssp.h"
#include"kinetic.h"
#include"derivative.h"
#include"symmetry.h"
#include"dipole.h"

using namespace std;

void getaverage(struct evector **aver,struct evector ***coo,int trajectory,int current,int start,int end)
{
	double x,y,z;
	int i,k;
	
	for(i=start;i<end;i++)
	{
		x=0.0;y=0.0;z=0.0;
		for(k=0;k<trajectory;k++)
		{
			x=x+coo[current][k][i].x;
			y=y+coo[current][k][i].y;
			z=z+coo[current][k][i].z;
		}
		aver[current][i].x=x/trajectory;
		aver[current][i].y=y/trajectory;
		aver[current][i].z=z/trajectory;
		aver[current][i].label=aver[current-1][i].label;
		aver[current][i].spin=aver[current-1][i].spin;
	}

	return;
}


void dvms(struct evector *R,double variance,int sym)
{
	int i,j,walker,time,al,be;
        int count=0,count2=0;
        int *order; 
        double cost=0.0;
        order=new int[nels];
	struct evector *temp1,*temp2,*neighbour;
	double boundary1,boundary2,d1,d2;
	double alpha,gamma;
	temp1=new evector[nels];
	temp2=new evector[nels];
	neighbour=new evector[nels];
	for(i=0;i<nels;i++) shift(average[0][i],R[i]);
	for(i=0;i<trajectory;i++)
		for(j=0;j<nels;j++) shift(coor[0][i][j],average[0][j]);
	//time=1;
  int read;
  read=2;
  //cout<<"Read walkers?: 1.Yes  2.No"; cin>>read;
  if(read==1)
  {
     ifstream in;
     in.open("walker.txt");
     for(i=0;i<trajectory;i++)
     {   in>>read;
         for(j=0;j<nels;j++)
            in>>coor[0][i][j].x>>coor[0][i][j].y>>coor[0][i][j].z;
     }
     in.close();
  }
  double *signjudge;
  signjudge=new double[trajectory]; 
  for(i=0;i<trajectory;i++)
  {	
	  signjudge[i]=doofus(coor[0][i]);//this may include multi-configurations, recommend for ground
	  //signjudge[i]=doofus_ground(coor[0][i]);//this is RHF, recommand for excited
  }
  for(time=1;time<=timelength;time++)
  //do
	{
		cout<<"On time step: "<<time<<endl;
		cout<<"Voronoi has updated."<<endl;
		walker=0;
		do
		{
			for(i=0;i<nels;i++) shift(temp1[i],coor[time-1][walker][i]); 

			for(i=0;i<nels;i++)
			{
                                bool activate;
                                activate=(i<fa-fV||(i>=n_alpha&&i<n_alpha+fb-fV));
				if(temp1[i].label==valence[i]&&activate/*&&temp1[i].spin=="alpha"*/)
					xtconfig(temp1[i],temp2[i],variance);
				//else /*if(temp1[i].spin=="alpha")*/ xtconfig(temp1[i],temp2[i],variance/10);
				else shift(temp2[i],temp1[i]);
			}
                        //if(partialdoofus(temp2,temp1,1)<0.0||partialdoofus(temp2,temp1,2)<0.0) continue;
			if(doofus(temp2)/signjudge[walker]<0.0) {count2++;continue;}
			alpha=pow(doofus(temp2)/doofus(temp1),2);
			gamma=ran1(seed);
			if(alpha<gamma)
                        { /*for(i=0;i<nels;i++) shift(coor[time][walker][i],coor[time-1][walker][i]);
                          walker++;*/
                          count2++; continue; }
			else
			{                    //Hungarian Algorithm beta version  switch between dynamic and static (R)
				if(!ssp(/*R*/average[0/*time-1*/],temp2,0,fa,order,cost))
                                {  
                                   if(!ssp(/*R*/average[0/*time-1*/],temp2,n_alpha,n_alpha+fb,order,cost))
				   {
					for(j=0;j<nels;j++) shift(coor[time][walker][j],temp2[j]);
					signjudge[walker]=doofus(coor[time][walker]);//this may include multi-configurations, recommend for ground
					//signjudge[i]=doofus_ground(coor[time][walker]);//this is RHF, recommand for excited
					walker++;
				   }
                                   else { cout<<"Out of boundary at walker "<<walker<<" in time "<<time<<endl; count++;}
                                }
				else 
				{
					cout<<"Out of boundary at walker "<<walker<<" in time "<<time<<endl;
                                        count++;
				}
				
			}	
		}while(walker<trajectory);
                //KE(coor[time],0,nels);
                //dipolemoment(coor[time],chargex,chargey,chargez);
		getaverage(average,coor,trajectory,time,0,nels);
    //if(doofus(average[time])>=0.0) time+=1;
		if(sym==1) assignsymm(average,comb,time); 
	}//while(time<=timelength);
        cout<<"Rejected times: "<<count<<" "<<"count2: "<<count2<<endl;
	cout<<"DVMS: done"<<endl;
	delete []temp1;
	delete []temp2;
	delete []neighbour;
	delete []signjudge;
        delete []order; order=NULL;
	temp1=NULL; temp2=NULL; neighbour=NULL;
	return;
}





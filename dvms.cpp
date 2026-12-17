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
        //if(sym==1) identifysymm(R,nels);
        //energy=new double[nels+nels*(nels-1)/2+nels*N];
	int i,j,walker,time,al,be;
        //for(i=0;i<nels+nels*(nels-1)/2+nels*N;i++) energy[i]=0.0;
	struct evector *temp1,*temp2,*neighbour;
	double boundary1,boundary2,d1,d2;
	double alpha,gamma;
	temp1=new evector[nels];
	temp2=new evector[nels];
	neighbour=new evector[nels];
	for(i=0;i<nels;i++) shift(average[0][i],R[i]);
	for(i=0;i<trajectory;i++)
		for(j=0;j<nels;j++) shift(coor[0][i][j],average[0][j]);
	//int ccc=0;
        for(time=1;time<=timelength;time++)
	{
                //bool differ=0;  
		cout<<"On time step: "<<time<<endl;
		if(nels>4) updateV(average[time-1],facalpha,facbeta,distalpha[0],distbeta[0]);
		cout<<"Voronoi has updated."<<endl;
		walker=0;
                bool done=0;
		do
		{
			for(i=0;i<nels;i++) shift(temp1[i],coor[time-1][walker][i]); 

			for(i=0;i<nels;i++)
			{
				 bool activate;
                                activate=(i<fa||(i>=n_alpha&&i<n_alpha+fb));
				if(temp1[i].label==valence[i]&&activate/*&&temp1[i].spin=="alpha"*/)
					xtconfig(temp1[i],temp2[i],variance);
				//else /*if(temp1[i].spin=="alpha")*/ xtconfig(temp1[i],temp2[i],variance);
				else shift(temp2[i],temp1[i]);
			}
                        //if(partialdoofus(temp2,temp1,1)<0.0||partialdoofus(temp2,temp1,2)<0.0) continue;
			if(doofus(temp2)<0.0) {/*cout<<"wavefunction<0:"<<doofus(temp2)<<endl;*/continue;}
			alpha=pow(doofus(temp2)/doofus(temp1),2);
			gamma=ran1(seed);
			if(alpha<gamma)
                        { /*if(done) continue;
                          else
                          {
                              for(i=0;i<nels;i++) shift(temp2[i],temp1[i]);
                              done=1;
                           }
                           */
                           continue; 
                        }
			else
			/*{       int order[10];             //Hundarian Algorithm beta version
				if(!ssp(average[time-1],temp2,0,n_alpha,order)&&!ssp(average[time-1],temp2,n_alpha,nels,order))
				{       differ=0;
					//for(j=0;j<nels;j++) shift(coor[time][walker][j],temp2[j]);
					//walker++;
				}
				else 
				{
					cout<<"Out of boundary at walker "<<walker<<" in time "<<time<<endl;                           
				        differ=1; 
			        }
                          }*/
			  {
                                if(nels<=4) 
                                { for(i=0;i<nels;i++) shift(coor[time][walker][i],temp2[i]);
                                  walker++;
                                  continue;
                                } 
				boundary1=distance(temp2,average[time-1],0,fa);
				i=1;
				for(j=0;j<facalpha;j++)
				{
					if(boundary1>0.5*distalpha[0][j])
					{
						for(al=0;al<fa;al++) 
							shift(neighbour[al],average[time-1][permalpha[j][al]]);
						d1=distance(temp2,neighbour,0,fa);
						if(boundary1<=d1) i++;
						else {
                                                //re_permute(temp2,permalpha[j],0,fa); i=i+facalpha-j;
                                                break;}
					}
					else { i=i+facalpha-j; break;}
				}
				if(i==facalpha+1)
				{
					boundary2=distance(temp2,average[time-1],n_alpha,n_alpha+fb);
					for(j=0;j<facbeta;j++)
					{
						if(boundary2>0.5*distbeta[0][j])
						{
							for(be=n_alpha;be<n_alpha+fb;be++)
								shift(neighbour[be],average[time-1][permbeta[j][be-n_alpha]]);
							d2=distance(temp2,neighbour,n_alpha,n_alpha+fb);
							if(boundary2<=d2) i++;
							else {
                                                        //re_permute(temp2,permbeta[j],n_alpha,n_alpha+fb); i=i+facbeta-j;
                                                        break;}
						}
						else { i=i+facbeta-j; break;}
					}
				}
				if(i==facalpha+facbeta+1)
				{
                                        /*if(differ&&ccc==0)
                                        {ccc++;
                                         ofstream out;
                                        out.open("differ.dat");
                                        out<<differ<<endl;
                                        for(j=0;j<nels;j++)
                                        { out<<temp2[j].x<<" "<<temp2[j].y<<" "<<temp2[j].z<<endl; }
                                        out<<endl;
                                        for(j=0;j<nels;j++)
                                        { out<<average[time-1][j].x<<" "<<average[time-1][j].y<<" "<<average[time-1][j].z<<endl; }
                                        out<<endl;
                                        for(j=0;j<facalpha;j++)
                                        { out<<distalpha[j]<<" ";
                                          for(int aaa=0;aaa<fa;aaa++) out<<permalpha[j][aaa]<<" ";
                                          out<<endl;
                                        }
                                        out<<endl;
                                        for(j=0;j<facbeta;j++)
                                        { out<<distbeta[j]<<" ";
                                          for(int aaa=0;aaa<fa;aaa++) out<<permbeta[j][aaa]<<" ";
                                          out<<endl;
                                        }
                                        out.close();
                                        }*/
					for(j=0;j<nels;j++) shift(coor[time][walker][j],temp2[j]);
					walker++;
                                        done=0;
				}
				else
				{

					cout<<"Out of boundary at walker "<<walker<<" in time "<<time<<endl;
                                       
				}
			}
			
		}while(walker<trajectory);
                //KE(coor[time],0,nels,time);
                //dipolemoment(coor[time],chargex,chargey,chargez);
		getaverage(average,coor,trajectory,time,0,nels);
                if(sym==1) assignsymm(average,comb,time);
	}
	cout<<"DVMS: done"<<endl;
        //energyout();
        //if(sym==1) releasesymm(nels);
        //delete []energy; energy=NULL;
	delete []temp1;
	delete []temp2;
	delete []neighbour;
	temp1=NULL; temp2=NULL; neighbour=NULL;
	return;
}





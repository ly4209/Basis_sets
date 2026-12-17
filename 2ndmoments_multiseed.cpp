#include<iostream>
#include<fstream>
#include<iomanip>
#include"string.h"
#include<cmath>

using namespace std;

struct particle 
{
	double x,y,z;
	double charge;
};

int main()
{
	int i,j,k,m,n,v;
	int label;
	double ee,en;
  char word;
  string name,startname;
  string s;
  string coma;
  int seedn;
  int startseed;
  int num=500,nels,nnu;
  int e1, e2, n1, n2;
  bool flag;
  cout<<"please input the number of nucleus:"; cin>>nnu;
  cout<<"please input the number of electrons:"; cin>>nels;
  cout<<"please input seed number:"; cin>>seedn;
  cout<<"please input the start seed (seed is coherent):"; cin>>startseed;
  struct particle *nucleus;
  struct particle **average;
  struct particle **electrons;
  nucleus=new particle[nnu];
  average=new particle *[seedn];
  for(i=0;i<seedn;i++) average[i]=new particle[nels];
  electrons=new particle *[num];
  for(i=0;i<num;i++) electrons[i]=new particle[nels];
  ifstream input;
  ofstream output;

  //Calculating variance
  output.open("2ndmomenets.csv");
  double x2,y2,z2;
  struct particle *global;
  global=new particle[nels];
  for(i=0;i<nels;i++)
  {global[i].x=0.0; global[i].y=0.0; global[i].z=0.0;}
  for(v=0;v<seedn;v++)
  {
	  for(i=0;i<nels;i++)
	  {average[v][i].x=0.0; average[v][i].y=0.0; average[v][i].z=0.0;}
	  s=to_string(startseed-v);
	  const char *mystr=(s.append("-distribution.csv")).c_str();
	  cout<<mystr<<endl;
	  input.open(mystr);
	  for(k=0;k<num;k++)
	  {
		  input>>ee>>word;
		  for(i=0;i<nels;i++)
		  {
			  electrons[k][i].charge=-1.0;
			  input>>electrons[k][i].x>>word>>electrons[k][i].y>>word>>electrons[k][i].z>>word;
			  average[v][i].x+=electrons[k][i].x/num;
			  average[v][i].y+=electrons[k][i].y/num;
			  average[v][i].z+=electrons[k][i].z/num;
		  }
	  }
	  input.close();
	  for(i=0;i<nels;i++)
	  {
		  x2=0.0; y2=0.0; z2=0.0;
		  for(k=0;k<num;k++)
		  {
			  x2+=pow(electrons[k][i].x-average[v][i].x,2)/num;
			  y2+=pow(electrons[k][i].y-average[v][i].y,2)/num;
			  z2+=pow(electrons[k][i].z-average[v][i].z,2)/num;
		  }
		  output<<average[v][i].x<<","<<average[v][i].y<<","<<average[v][i].z<<","<<x2<<","<<y2<<","<<z2<<","<<endl;
		  global[i].x+=x2/seedn; global[i].y+=y2/seedn; global[i].z+=z2/seedn;
	  }
	  output<<endl;
  }
  for(i=0;i<nels;i++) 
	  output<<global[i].x<<","<<global[i].y<<","<<global[i].z<<","<<endl;
  output.close();
  
  // Calculating symmetry and distance
  double sx,sy,sz;
  for(i=0;i<nels;i++)
  {global[i].x=0.0; global[i].y=0.0; global[i].z=0.0;}
  struct particle **symm;
  symm= new particle *[seedn];
  for(i=0;i<seedn;i++) symm[i]=new particle[nels/2];
  double **distance;
  distance=new double*[seedn+1];
  for(i=0;i<seedn+1;i++) distance[i]=new double[nels];
  for(i=0;i<nels;i++)
  {  distance[seedn][i]=0.0; }
  input.open("nucleus.dat");
  switch(nnu)
  {
  case 2:
	  cout<<"It is N2"<<endl;
	  for(k=0;k<2;k++)
	  {
		  input>>nucleus[k].charge>>nucleus[k].x>>nucleus[k].y>>nucleus[k].z;
		  cout<<nucleus[k].charge<<" "<<nucleus[k].x<<" "<<nucleus[k].y<<" "<<nucleus[k].z<<endl;
	  }
	  for(v=0;v<seedn;v++)
	  {
		  sz=(sqrt(average[v][0].x*average[v][0].x+average[v][0].y*average[v][0].y+average[v][0].z*average[v][0].z)+
			  sqrt(average[v][1].x*average[v][1].x+average[v][1].y*average[v][1].y+average[v][1].z*average[v][1].z)+
			  sqrt(average[v][7].x*average[v][7].x+average[v][7].y*average[v][7].y+average[v][7].z*average[v][7].z)+
			  sqrt(average[v][8].x*average[v][8].x+average[v][8].y*average[v][8].y+average[v][8].z*average[v][8].z))/4;
		  distance[v][0]=sz-fabs(nucleus[0].z);
		  symm[v][0].x=0.0; symm[v][0].y=0.0; symm[v][0].z=sz;
		  symm[v][1].x=0.0; symm[v][1].y=0.0; symm[v][1].z=-sz;
		  sx=(sqrt(average[v][2].x*average[v][2].x+average[v][2].y*average[v][2].y+average[v][2].z*average[v][2].z)+
			  sqrt(average[v][3].x*average[v][3].x+average[v][3].y*average[v][3].y+average[v][3].z*average[v][3].z)+
			  sqrt(average[v][4].x*average[v][4].x+average[v][4].y*average[v][4].y+average[v][4].z*average[v][4].z)+
			  sqrt(average[v][9].x*average[v][9].x+average[v][9].y*average[v][9].y+average[v][9].z*average[v][9].z)+
			  sqrt(average[v][10].x*average[v][10].x+average[v][10].y*average[v][10].y+average[v][10].z*average[v][10].z)+
			  sqrt(average[v][11].x*average[v][11].x+average[v][11].y*average[v][11].y+average[v][11].z*average[v][11].z))/6;
		  distance[v][1]=sx;
		  symm[v][2].x=sx; symm[v][2].y=0.0; symm[v][2].z=0.0;
		  symm[v][3].x=-sx/2; symm[v][3].y=-sx*sqrt(3.0)/2; symm[v][3].z=0.0;
		  symm[v][4].x=-sx/2; symm[v][4].y=sx*sqrt(3.0)/2; symm[v][4].z=0.0;
		  symm[v][5].x=average[v][5].x; symm[v][5].y=average[v][5].y; symm[v][5].z=average[v][5].z; 
		  symm[v][6].x=average[v][6].x; symm[v][6].y=average[v][6].y; symm[v][6].z=average[v][6].z; 
		  for(i=0;i<nels/2;i++)
		  {
			  global[i].x+=symm[v][i].x/seedn; global[i].y+=symm[v][i].y/seedn; global[i].z+=symm[v][i].z/seedn;
		  }
		  distance[seedn][0]+=distance[v][0]/seedn;
		  distance[seedn][1]+=distance[v][1]/seedn;
	  } 
	  output.open("1stmoment&distance.csv");
	  for(i=0;i<nels/2;i++)
	  {
		  sx=0.0; sy=0.0; sz=0.0;
		  for(v=0;v<seedn;v++)
		  {
			  sx+=pow(symm[v][i].x-global[i].x,2)/seedn;
			  sy+=pow(symm[v][i].y-global[i].y,2)/seedn;
			  sz+=pow(symm[v][i].z-global[i].z,2)/seedn;
		  }
		  output<<global[i].x<<","<<global[i].y<<","<<global[i].z<<","<<sqrt(sx/seedn)<<","<<sqrt(sy/seedn)<<","<<sqrt(sz/seedn)<<","<<endl;
	  }
	  output<<endl;
	  sx=0.0;sy=0.0;sz=0.0;
	  for(v=0;v<seedn;v++)
	  {
		  sx+=pow(distance[v][0]-distance[seedn][0],2)/seedn;
		  sy+=pow(distance[v][1]-distance[seedn][1],2)/seedn;
	  }
	  output<<distance[seedn][0]<<","<<sqrt(sx/seedn)<<","<<distance[seedn][1]<<","<<sqrt(sy/seedn)<<","<<endl;
	  output.close();
	  cout<<"DONE"<<endl;
	  break;
	  
  case 3:
	  cout<<"It is water"<<endl;
	  for(k=0;k<3;k++)
	  {
		  input>>nucleus[k].charge>>nucleus[k].x>>nucleus[k].y>>nucleus[k].z;
		  cout<<nucleus[k].charge<<" "<<nucleus[k].x<<" "<<nucleus[k].y<<" "<<nucleus[k].z<<endl;
	  }
	  for(v=0;v<seedn;v++)
	  {
		  sx=(fabs(average[v][0].x)+fabs(average[v][1].x)+fabs(average[v][5].x)+fabs(average[v][6].x))/4;
		  sy=(fabs(average[v][0].y)+fabs(average[v][1].y)+fabs(average[v][5].y)+fabs(average[v][6].y))/4;
		  symm[v][0].x=-sx; symm[v][0].y=-sy; symm[v][0].z=0.0;
		  symm[v][1].x=sx; symm[v][1].y=-sy; symm[v][1].z=0.0;
		  sz=(fabs(average[v][2].z)+fabs(average[v][3].z)+fabs(average[v][7].z)+fabs(average[v][8].z))/4;
		  sy=(fabs(average[v][2].y)+fabs(average[v][3].y)+fabs(average[v][7].y)+fabs(average[v][8].y))/4;
		  symm[v][2].x=0.0; symm[v][2].y=sy; symm[v][2].z=sz;
		  symm[v][3].x=0.0; symm[v][3].y=sy; symm[v][3].z=-sz;
		  symm[v][4].x=average[v][4].x; symm[v][4].y=average[v][4].y; symm[v][4].z=average[v][4].z; 
		  for(i=0;i<nels/2;i++)
		  {
			  global[i].x+=symm[v][i].x/seedn; global[i].y+=symm[v][i].y/seedn; global[i].z+=symm[v][i].z/seedn;
		  }
		  for(i=0;i<nnu;i++)
		  {
			  if(nucleus[i].charge==8.0)
			  {
				  distance[v][0]=sqrt(pow(symm[v][0].x-nucleus[i].x,2)+pow(symm[v][0].y-nucleus[i].y,2)+pow(symm[v][0].z-nucleus[i].z,2));
				  distance[seedn][0]+=distance[v][0]/seedn;
				  distance[v][1]=sqrt(pow(symm[v][2].x-nucleus[i].x,2)+pow(symm[v][2].y-nucleus[i].y,2)+pow(symm[v][2].z-nucleus[i].z,2));
				  distance[seedn][1]+=distance[v][1]/seedn;
				  distance[v][2]=acos(((symm[v][0].x-nucleus[i].x)*(symm[v][1].x-nucleus[i].x)+(symm[v][0].y-nucleus[i].y)*(symm[v][1].y-nucleus[i].y)+(symm[v][0].z-nucleus[i].z)*(symm[v][1].z-nucleus[i].z))
					  /(sqrt(pow(symm[v][0].x-nucleus[i].x,2)+pow(symm[v][0].y-nucleus[i].y,2)+pow(symm[v][0].z-nucleus[i].z,2))*sqrt(pow(symm[v][1].x-nucleus[i].x,2)+pow(symm[v][1].y-nucleus[i].y,2)+pow(symm[v][1].z-nucleus[i].z,2))));
				  distance[seedn][2]+=distance[v][2]/seedn;
			  }
		  }
	  } 
	  output.open("1stmoment&distance.csv");
	  for(i=0;i<nels/2;i++)
	  {
		  sx=0.0; sy=0.0; sz=0.0;
		  for(v=0;v<seedn;v++)
		  {
			  sx+=pow(symm[v][i].x-global[i].x,2)/seedn;
			  sy+=pow(symm[v][i].y-global[i].y,2)/seedn;
			  sz+=pow(symm[v][i].z-global[i].z,2)/seedn;
		  }
		  output<<global[i].x<<","<<global[i].y<<","<<global[i].z<<","<<sqrt(sx/seedn)<<","<<sqrt(sy/seedn)<<","<<sqrt(sz/seedn)<<","<<endl;
	  }
	  output<<endl;
	  sx=0.0;sy=0.0;sz=0.0;
	  for(v=0;v<seedn;v++)
	  {
		  sx+=pow(distance[v][0]-distance[seedn][0],2)/seedn;
		  sy+=pow(distance[v][1]-distance[seedn][1],2)/seedn;
		  sz+=pow(distance[v][2]-distance[seedn][2],2)/seedn;
	  }
	  output<<distance[seedn][0]<<","<<sqrt(sx/seedn)<<","<<distance[seedn][1]<<","<<sqrt(sy/seedn)<<","<<distance[seedn][2]<<","<<sqrt(sz/seedn)<<","<<endl;
	  output.close();
	  cout<<"DONE"<<endl;
	  break;
  
  case 4:
	  cout<<"It is CH2O"<<endl;
	  for(k=0;k<4;k++)
	  {
		  input>>nucleus[k].charge>>nucleus[k].x>>nucleus[k].y>>nucleus[k].z;
		  cout<<nucleus[k].charge<<" "<<nucleus[k].x<<" "<<nucleus[k].y<<" "<<nucleus[k].z<<endl;
	  }
	  for(v=0;v<seedn;v++)
	  {
		  sy=(fabs(average[v][0].y)+fabs(average[v][1].y)+fabs(average[v][8].y)+fabs(average[v][9].y))/4;
		  sz=(fabs(average[v][0].z)+fabs(average[v][1].z)+fabs(average[v][8].z)+fabs(average[v][9].z))/4;
		  symm[v][0].x=0.0; symm[v][0].y=sy; symm[v][0].z=sz;
		  symm[v][1].x=0.0; symm[v][1].y=-sy; symm[v][1].z=sz;
		  sx=(fabs(average[v][2].x)+fabs(average[v][3].x)+fabs(average[v][10].x)+fabs(average[v][11].x))/4;
		  sz=(fabs(average[v][2].z)+fabs(average[v][3].z)+fabs(average[v][10].z)+fabs(average[v][11].z))/4;
		  symm[v][2].x=sx; symm[v][2].y=0.0; symm[v][2].z=-sz;
		  symm[v][3].x=-sx; symm[v][3].y=0.0; symm[v][3].z=-sz;
		  sx=(fabs(average[v][4].x)+fabs(average[v][5].x)+fabs(average[v][12].x)+fabs(average[v][13].x))/4;
		  sz=(fabs(average[v][4].z)+fabs(average[v][5].z)+fabs(average[v][12].z)+fabs(average[v][13].z))/4;
		  symm[v][4].x=sx; symm[v][4].y=0.0; symm[v][4].z=sz;
		  symm[v][5].x=-sx; symm[v][5].y=0.0; symm[v][5].z=sz;
		  symm[v][6].x=average[v][6].x; symm[v][6].y=average[v][6].y; symm[v][6].z=average[v][6].z; 
		  symm[v][7].x=average[v][7].x; symm[v][7].y=average[v][7].y; symm[v][7].z=average[v][7].z; 
		  for(i=0;i<nels/2;i++)
		  {
			  global[i].x+=symm[v][i].x/seedn; global[i].y+=symm[v][i].y/seedn; global[i].z+=symm[v][i].z/seedn;
		  }
		  for(i=0;i<nnu;i++)
		  {
			  if(nucleus[i].charge==6.0)
			  {
				  distance[v][0]=sqrt(pow(symm[v][2].x-nucleus[i].x,2)+pow(symm[v][2].y-nucleus[i].y,2)+pow(symm[v][2].z-nucleus[i].z,2));
				  distance[seedn][0]+=distance[v][0]/seedn;
				  distance[v][4]=sqrt(pow(symm[v][0].x-nucleus[i].x,2)+pow(symm[v][0].y-nucleus[i].y,2)+pow(symm[v][0].z-nucleus[i].z,2));
				  distance[seedn][4]+=distance[v][4]/seedn;
			  }
			  if(nucleus[i].charge==8.0)
			  {
				  distance[v][1]=sqrt(pow(symm[v][4].x-nucleus[i].x,2)+pow(symm[v][4].y-nucleus[i].y,2)+pow(symm[v][4].z-nucleus[i].z,2));
				  distance[seedn][1]+=distance[v][1]/seedn;
				  distance[v][2]=acos(((symm[v][4].x-nucleus[i].x)*(symm[v][5].x-nucleus[i].x)+(symm[v][4].y-nucleus[i].y)*(symm[v][5].y-nucleus[i].y)+(symm[v][4].z-nucleus[i].z)*(symm[v][5].z-nucleus[i].z))
					  /(sqrt(pow(symm[v][4].x-nucleus[i].x,2)+pow(symm[v][4].y-nucleus[i].y,2)+pow(symm[v][4].z-nucleus[i].z,2))*sqrt(pow(symm[v][5].x-nucleus[i].x,2)+pow(symm[v][5].y-nucleus[i].y,2)+pow(symm[v][5].z-nucleus[i].z,2))));
				  distance[seedn][2]+=distance[v][2]/seedn;
			  }
		  }
		  distance[v][3]=acos(((symm[v][0].x-nucleus[0].x)*(symm[v][0].x-nucleus[1].x)+(symm[v][0].y-nucleus[0].y)*(symm[v][0].y-nucleus[1].y)+(symm[v][0].z-nucleus[0].z)*(symm[v][0].z-nucleus[1].z))
					  /(sqrt(pow(symm[v][0].x-nucleus[0].x,2)+pow(symm[v][0].y-nucleus[0].y,2)+pow(symm[v][0].z-nucleus[0].z,2))*sqrt(pow(symm[v][0].x-nucleus[1].x,2)+pow(symm[v][0].y-nucleus[1].y,2)+pow(symm[v][0].z-nucleus[1].z,2))));
		  distance[seedn][3]+=distance[v][3]/seedn;
	  } 
	  output.open("1stmoment&distance.csv");
	  for(i=0;i<nels/2;i++)
	  {
		  sx=0.0; sy=0.0; sz=0.0;
		  for(v=0;v<seedn;v++)
		  {
			  sx+=pow(symm[v][i].x-global[i].x,2)/seedn;
			  sy+=pow(symm[v][i].y-global[i].y,2)/seedn;
			  sz+=pow(symm[v][i].z-global[i].z,2)/seedn;
		  }
		  output<<global[i].x<<","<<global[i].y<<","<<global[i].z<<","<<sqrt(sx/seedn)<<","<<sqrt(sy/seedn)<<","<<sqrt(sz/seedn)<<","<<endl;
	  }
	  output<<endl;
	  sx=0.0;sy=0.0;sz=0.0;
	  for(v=0;v<seedn;v++)
	  {
		  sx+=pow(distance[v][0]-distance[seedn][0],2)/seedn;
		  sy+=pow(distance[v][1]-distance[seedn][1],2)/seedn;
		  sz+=pow(distance[v][2]-distance[seedn][2],2)/seedn;
		  distance[seedn][nels-1]+=pow(distance[v][3]-distance[seedn][3],2)/seedn;
		  distance[seedn][nels-2]+=pow(distance[v][4]-distance[seedn][4],2)/seedn;
	  }
	  output<<distance[seedn][0]<<","<<sqrt(sx/seedn)<<","<<distance[seedn][1]<<","<<sqrt(sy/seedn)<<","<<
		  distance[seedn][2]<<","<<sqrt(sz/seedn)<<","<<distance[seedn][3]<<","<<sqrt(distance[seedn][nels-1]/seedn)<<","<<distance[seedn][4]<<","<<sqrt(distance[seedn][nels-2]/seedn)<<","<<endl;
	  output.close();
	  cout<<"DONE"<<endl;
	  break;

  case 6:
	  cout<<"It is CH3OH"<<endl;
	  for(k=0;k<6;k++)
	  {
		  input>>nucleus[k].charge>>nucleus[k].x>>nucleus[k].y>>nucleus[k].z;
		  cout<<nucleus[k].charge<<" "<<nucleus[k].x<<" "<<nucleus[k].y<<" "<<nucleus[k].z<<endl;
	  }
	  for(v=0;v<seedn;v++)
	  {
		  sx=(fabs(average[v][0].x)+fabs(average[v][9].x))/2;
		  sz=(fabs(average[v][0].z)+fabs(average[v][9].z))/2;
		  symm[v][0].x=-sx; symm[v][0].y=0.0; symm[v][0].z=-sz;
		  sx=(fabs(average[v][1].x)+fabs(average[v][6].x)+fabs(average[v][10].x)+fabs(average[v][15].x))/4;
		  sy=(fabs(average[v][1].y)+fabs(average[v][6].y)+fabs(average[v][10].y)+fabs(average[v][15].y))/4;
		  sz=(fabs(average[v][1].z)+fabs(average[v][6].z)+fabs(average[v][10].z)+fabs(average[v][15].z))/4;
		  symm[v][1].x=-sx; symm[v][1].y=-sy; symm[v][1].z=sz;
		  symm[v][6].x=-sx; symm[v][6].y=sy; symm[v][6].z=sz;
		  sx=(fabs(average[v][2].x)+fabs(average[v][3].x)+fabs(average[v][11].x)+fabs(average[v][12].x))/4;
		  sy=(fabs(average[v][2].y)+fabs(average[v][3].y)+fabs(average[v][11].y)+fabs(average[v][12].y))/4;
		  sz=(fabs(average[v][2].z)+fabs(average[v][3].z)+fabs(average[v][11].z)+fabs(average[v][12].z))/4;
		  symm[v][2].x=sx; symm[v][2].y=sy; symm[v][2].z=-sz;
		  symm[v][3].x=sx; symm[v][3].y=-sy; symm[v][3].z=-sz;
		  sx=(fabs(average[v][4].x)+fabs(average[v][13].x))/2;
		  sz=(fabs(average[v][4].z)+fabs(average[v][13].z))/2;
		  symm[v][4].x=sx; symm[v][4].y=0.0; symm[v][4].z=-sz;
		  sx=(fabs(average[v][5].x)+fabs(average[v][14].x))/2;
		  sz=(fabs(average[v][5].z)+fabs(average[v][14].z))/2;
		  symm[v][5].x=sx; symm[v][5].y=0.0; symm[v][5].z=sz;
		  symm[v][7].x=average[v][7].x; symm[v][7].y=average[v][7].y; symm[v][7].z=average[v][7].z; 
		  symm[v][8].x=average[v][8].x; symm[v][8].y=average[v][8].y; symm[v][8].z=average[v][8].z; 
		  for(i=0;i<nels/2;i++)
		  {
			  global[i].x+=symm[v][i].x/seedn; global[i].y+=symm[v][i].y/seedn; global[i].z+=symm[v][i].z/seedn;
		  }

		  for(i=0;i<nnu;i++)
		  {
			  if(nucleus[i].charge==6.0)
			  {
				  distance[v][0]=(sqrt(pow(symm[v][0].x-nucleus[i].x,2)+pow(symm[v][0].y-nucleus[i].y,2)+pow(symm[v][0].z-nucleus[i].z,2))+
					  sqrt(pow(symm[v][1].x-nucleus[i].x,2)+pow(symm[v][1].y-nucleus[i].y,2)+pow(symm[v][1].z-nucleus[i].z,2))+
					  sqrt(pow(symm[v][6].x-nucleus[i].x,2)+pow(symm[v][6].y-nucleus[i].y,2)+pow(symm[v][6].z-nucleus[i].z,2)))/3;
				  distance[seedn][0]+=distance[v][0]/seedn;
				  distance[v][1]=sqrt(pow(symm[v][4].x-nucleus[i].x,2)+pow(symm[v][4].y-nucleus[i].y,2)+pow(symm[v][4].z-nucleus[i].z,2));
				  distance[seedn][1]+=distance[v][1]/seedn;
			  }
			  if(nucleus[i].charge==8.0)
			  {
				  distance[v][2]=sqrt(pow(symm[v][2].x-nucleus[i].x,2)+pow(symm[v][2].y-nucleus[i].y,2)+pow(symm[v][2].z-nucleus[i].z,2));
				  distance[seedn][2]+=distance[v][2]/seedn;
				  distance[v][3]=acos(((symm[v][2].x-nucleus[i].x)*(symm[v][3].x-nucleus[i].x)+(symm[v][2].y-nucleus[i].y)*(symm[v][3].y-nucleus[i].y)+(symm[v][2].z-nucleus[i].z)*(symm[v][3].z-nucleus[i].z))
					  /(sqrt(pow(symm[v][2].x-nucleus[i].x,2)+pow(symm[v][2].y-nucleus[i].y,2)+pow(symm[v][2].z-nucleus[i].z,2))*sqrt(pow(symm[v][3].x-nucleus[i].x,2)+pow(symm[v][3].y-nucleus[i].y,2)+pow(symm[v][3].z-nucleus[i].z,2))));
				  distance[seedn][3]+=distance[v][3]/seedn;
				  distance[v][4]=sqrt(pow(symm[v][5].x-nucleus[i].x,2)+pow(symm[v][5].y-nucleus[i].y,2)+pow(symm[v][5].z-nucleus[i].z,2));
				  distance[seedn][4]+=distance[v][4]/seedn;
			  }
		  }
	  } 
	  output.open("1stmoment&distance.csv");
	  for(i=0;i<nels/2;i++)
	  {
		  sx=0.0; sy=0.0; sz=0.0;
		  for(v=0;v<seedn;v++)
		  {
			  sx+=pow(symm[v][i].x-global[i].x,2)/seedn;
			  sy+=pow(symm[v][i].y-global[i].y,2)/seedn;
			  sz+=pow(symm[v][i].z-global[i].z,2)/seedn;
		  }
		  output<<global[i].x<<","<<global[i].y<<","<<global[i].z<<","<<sqrt(sx/seedn)<<","<<sqrt(sy/seedn)<<","<<sqrt(sz/seedn)<<","<<endl;
	  }
	  output<<endl;
	  sx=0.0;sy=0.0;sz=0.0;
	  for(v=0;v<seedn;v++)
	  {
		  sx+=pow(distance[v][0]-distance[seedn][0],2)/seedn;
		  sy+=pow(distance[v][1]-distance[seedn][1],2)/seedn;
		  sz+=pow(distance[v][2]-distance[seedn][2],2)/seedn;
		  distance[seedn][nels-1]+=pow(distance[v][3]-distance[seedn][3],2)/seedn;
		  distance[seedn][nels-2]+=pow(distance[v][4]-distance[seedn][4],2)/seedn;
	  }
	   output<<distance[seedn][0]<<","<<sqrt(sx/seedn)<<","<<distance[seedn][1]<<","<<sqrt(sy/seedn)<<","<<
		  distance[seedn][2]<<","<<sqrt(sz/seedn)<<","<<distance[seedn][3]<<","<<sqrt(distance[seedn][nels-1]/seedn)<<","<<distance[seedn][4]<<","<<sqrt(distance[seedn][nels-2]/seedn)<<","<<endl;
	  output.close();
	  cout<<"DONE"<<endl;
	  break;
  }
  input.close();
  return 0;
}
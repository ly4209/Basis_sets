#include<iostream>
#include<cstdlib>
#include<cmath>
#include<ctime>
#include<string>
#include"ele_gen.h"
#include"myheader.h"
using namespace std;

void ele_gen(struct evector *R)
{
  int i,j;
  int a,b;
  a=0; b=n_alpha;
  for(i=0;i<N;i++)
  {
     j=0;
     do
     {
        if(j<nucleus[i].charge&&a<n_alpha)
        { R[a].x=nucleus[i].r.x+ran1(seed)-0.5;
          R[a].y=nucleus[i].r.y+ran1(seed)-0.5;
          R[a].z=nucleus[i].r.z+ran1(seed)-0.5;
          a++;
          j++; }
        if(j<nucleus[i].charge&&b<nels)
        { R[b].x=nucleus[i].r.x+ran1(seed)-0.5;
          R[b].y=nucleus[i].r.y+ran1(seed)-0.5;
          R[b].z=nucleus[i].r.z+ran1(seed)-0.5;
          b++;
          j++; }
        if(a==n_alpha&&b==nels) break;
     }while(j<nucleus[i].charge);

  }
  if(b<nels) while(b<nels) { ranevector(R[b]); b++; } 
}

void ranevector(struct evector &R)
{
	R.x=(ran1(seed)-0.5);//0.52917720859;
	R.y=(ran1(seed)-0.5);//0.52917720859;
	R.z=(ran1(seed)-0.5);//0.52917720859;
	return;
}

double ran1(int &idum)
{
	static double r[97];
	static int iff;
	static long ix1,ix2,ix3;
	double rm1=0.0000038580247,rm2=0.0000074373773;
	double t;
	int m1=259200,m2=134456,m3=243000,ia1=7141,ia2=8121,ia3=4561;
	int ic1=54773,ic2=28411,ic3=51349;
	int j;
	
	if(idum<0||iff==0)
	{
		iff=1;
		ix1=(ic1-idum)%m1;
		ix1=(ia1*ix1+ic1)%m1;
		ix2=ix1%m2;
		ix1=(ia1*ix1+ic1)%m1;
		ix3=ix1%m3;
		for(j=0;j<97;j++)
		{
			ix1=(ia1*ix1+ic1)%m1;
			ix2=(ia2*ix2+ic2)%m2;
            r[j]=(double(ix1)+double(ix2)*rm2)*rm1;
		}
		idum=1;
	}
	ix1=(ia1*ix1+ic1)%m1;
	ix2=(ia2*ix2+ic2)%m2;
	ix3=(ia3*ix3+ic3)%m3;
	j=int((97*ix3)/m3);
	if(j>96||j<0)
	{
		cout<<"abnormal exit"<<endl;
		return 1;
	}
	t=r[j];
	r[j]=(float(ix1)+float(ix2)*rm2)*rm1;
	return t;
}


